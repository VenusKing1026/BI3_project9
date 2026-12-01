"""Audit CloneTrack on the team ZIPs without modifying upstream or its thresholds."""
import argparse
from collections import Counter, defaultdict
from bisect import bisect_left
from functools import lru_cache
import json
from math import isclose
from pathlib import Path
from statistics import mean

from .calibrate import predict
from .clonetrack_adapter import clonetrack_pvalues
from .evaluate import detection_metrics
from .fold_change import fold_change
from .simulation_zip import read_cohort


def audit_subject(record, fisher):
    samples, totals = record["sample_counts"], record["sample_totals"]
    clones = record["labels"]
    scores = clonetrack_pvalues(samples, totals, clone_ids=clones)
    baseline = samples[0]
    baseline_norm = totals[0] // 2
    visits = len(samples) - 1
    best_raw, best_unclipped = {}, {}
    for followup, total in zip(samples[1:], totals[1:]):
        universe = [clone for clone in clones if baseline[clone] or followup[clone]]
        for clone in universe:
            x, y = baseline[clone], followup[clone]
            if x * total > y * baseline_norm:
                continue
            if not (0 <= x <= baseline_norm and 0 <= y <= total):
                raise ValueError(f"Invalid Fisher table for {record['replicate_id']} / {clone}")
            raw = fisher(x, y, baseline_norm, total)
            best_raw[clone] = min(best_raw.get(clone, 1.0), raw)
            corrected = raw * len(universe) * visits
            best_unclipped[clone] = min(best_unclipped.get(clone, corrected), corrected)
    for clone, score in scores.items():
        if not isclose(score, min(1.0, best_unclipped.get(clone, 1.0)),
                       rel_tol=1e-12, abs_tol=1e-15):
            raise ValueError(f"Upstream p-value mismatch for {record['replicate_id']} / {clone}")
    return scores, best_raw, best_unclipped


def accumulate(row, metrics):
    row.update({key: metrics[key] for key in ("tp", "fp", "tn", "fn")})
    for key in ("fpr", "recall"):
        if metrics[key] is not None:
            row[key + "_sum"] += metrics[key]
            row[key + "_n"] += 1


def mean_rate(row, key):
    return row[key + "_sum"] / row[key + "_n"] if row[key + "_n"] else None


def audit(train, test, baseline):
    from scipy.stats import fisher_exact

    @lru_cache(maxsize=200_000)
    def fisher(x, y, nx, ny):
        return float(fisher_exact([[x, nx - x], [y, ny - y]]).pvalue)

    thresholds = (1e-6, 1e-5, 1e-4, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1,
                  0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
    fold_thresholds = (2, 2.25, 2.5, 2.75, 3, 3.5, 4, 4.5, 5, 6, 8, 12)
    calibrated = baseline["threshold"]
    saved = {r["replicate_id"]: r for r in baseline["replicates"]}
    output = {}
    comparisons = {}
    achieved = {}
    for split, path in (("train", train), ("test", test)):
        summary = defaultdict(Counter)
        curves = defaultdict(lambda: defaultdict(Counter))
        fold_curves = defaultdict(lambda: defaultdict(Counter))
        histograms = defaultdict(lambda: defaultdict(Counter))
        edges = (1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.5, 1.0)
        null_pairs = defaultdict(list)
        seen_condition_pairs = set()
        for record in read_cohort(path, split):
            condition, labels = record["condition"], record["labels"]
            scores, raw, unclipped = audit_subject(record, fisher)
            clone_ids = tuple(labels)
            actual = [labels[clone] for clone in clone_ids]
            aligned_scores = [scores[clone] for clone in clone_ids]
            calls = [predict(p, calibrated, higher_is_positive=False, eligible=p < 1)
                     for p in aligned_scores]
            metrics = detection_metrics(actual, calls)
            unit = condition, record["pair_id"]
            if unit in seen_condition_pairs:
                raise ValueError(f"Duplicate condition and pair: {unit}")
            seen_condition_pairs.add(unit)
            if condition in ("null_fixed", "null_ctms"):
                null_pairs[record["pair_id"]].append(metrics["fpr"])
            if split == "test":
                reference = saved[record["replicate_id"]]
                if any(metrics[key] != reference[key] for key in ("tp", "fp", "tn", "fn")):
                    raise ValueError(f"Saved counts differ for {record['replicate_id']}")
            row = summary[condition]
            accumulate(row, metrics)
            row["subjects"] += 1
            row["evaluated"] += len(scores)
            row["direction_eligible"] += len(raw)
            row["adjusted_p_equal_1"] += sum(p == 1 for p in scores.values())
            row["adjusted_p_below_1"] += sum(p < 1 for p in scores.values())
            row["predicted_positive"] += sum(calls)
            for key, values in (("minimum_raw_p", raw), ("minimum_unclipped_adjusted_p", unclipped),
                                ("minimum_adjusted_p", scores)):
                if values:
                    row[key] = min(row.get(key, float("inf")), min(values.values()))
            for key, values in (("best_raw", raw), ("adjusted", scores)):
                histograms[condition][key].update(bisect_left(edges, p) for p in values.values())
            for cut in thresholds:
                counts = detection_metrics(actual, (p < 1 and p <= cut for p in aligned_scores))
                accumulate(curves[condition][cut], counts)
            if condition in ("null_fixed", "null_ctms", "mixed_fixed", "mixed_ctms"):
                folds = [fold_change([sample[clone] for sample in record["sample_counts"]],
                                     record["sample_totals"])[1] for clone in clone_ids]
                for cut in fold_thresholds:
                    counts = detection_metrics(actual, (score >= cut for score in folds))
                    accumulate(fold_curves[condition][cut], counts)
        for condition, row in summary.items():
            row["proportion_adjusted_p_equal_1"] = row["adjusted_p_equal_1"] / row["evaluated"]
            for key in ("fpr", "recall"):
                row[key] = mean_rate(row, key)
                row.pop(key + "_sum", None)
                row.pop(key + "_n", None)
            row["p_value_histograms"] = {
                key: [histograms[condition][key][index] for index in range(len(edges))]
                for key in ("best_raw", "adjusted")
            }
            row["histogram_upper_edges"] = edges
            row["operating_points"] = [
                dict(threshold=cut, tp=c["tp"], fp=c["fp"], tn=c["tn"], fn=c["fn"],
                     fpr=mean_rate(c, "fpr"), recall=mean_rate(c, "recall"))
                for cut, c in curves[condition].items()
            ]
        output[split] = dict(summary)
        achieved[split] = mean(mean(rates) for rates in null_pairs.values())
        comparisons[split] = []
        for method, grid, by_condition in (("CloneTrack", thresholds, curves),
                                           ("Fold Change", fold_thresholds, fold_curves)):
            for depth in ("fixed", "ctms"):
                for cut in grid:
                    null = by_condition[f"null_{depth}"][cut]
                    signal = by_condition[f"mixed_{depth}"][cut]
                    comparisons[split].append(dict(
                        series=f"{method} / {depth}", threshold=cut,
                        fpr=mean_rate(null, "fpr"), recall=mean_rate(signal, "recall"),
                    ))
    for split, key in (("train", "tuning_fpr"), ("test", "held_out_mean_null_fpr")):
        if not isclose(achieved[split], baseline[key], rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"Recomputed {split} FPR differs from the saved result")
    return output, comparisons, achieved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("train", "test", "baseline", "output"):
        parser.add_argument(argument, type=Path)
    parser.add_argument("--figures", type=Path)
    args = parser.parse_args()
    baseline = json.loads(args.baseline.read_text(encoding="utf-8"))
    reported = baseline["methods"]["clonetrack"]
    conditions, comparisons, achieved = audit(args.train, args.test, reported)
    result = dict(
        target_fpr=baseline["target_fpr"], calibrated_threshold=reported["threshold"],
        eligibility_rule="adjusted p < 1",
        train_achieved_fpr=achieved["train"], test_achieved_fpr=achieved["test"],
        scores_match_upstream=True,
        conditions=conditions, threshold_sweeps=comparisons,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if args.figures:
        from .plot_results import plot_results
        plot_results(comparisons["test"], [], [], args.figures)


if __name__ == "__main__":
    main()
