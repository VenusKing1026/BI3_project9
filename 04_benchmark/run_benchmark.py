"""Run the available benchmark methods on prepared tuning and held-out cohorts."""
import argparse
from hashlib import sha256
from math import inf, nextafter
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path
import platform
from collections import Counter

from .brute_force import optimal_partitions
from .calibrate import calibrate_threshold, predict
from .clonetrack_adapter import clonetrack_pvalues, clonetrack_style
from .evaluate import detection_metrics, precision_recall, summarize_replicates
from .fold_change import fold_change


def dp_scores(record):
    """Legacy refit mode, loaded only when explicitly used."""
    from .team_dp import dp_scores as refit
    return refit(record)



def _fold_scores(repertoire):
    samples, totals = repertoire["sample_counts"], repertoire["sample_totals"]
    return {
        clone: fold_change([sample.get(clone, 0) for sample in samples], totals)[1]
        for clone in repertoire["labels"]
    }


def _clone_scores(repertoire):
    return clonetrack_pvalues(repertoire["sample_counts"], repertoire["sample_totals"],
                             clone_ids=repertoire["labels"])


METHODS = {
    "dp": (dp_scores, True, lambda score: score > 0),
    "clonetrack_style": (clonetrack_style, False, lambda p: p < 1),
    "fold_change": (_fold_scores, True, lambda score: score >= 2),
    "clonetrack": (_clone_scores, False, lambda score: score < 1),
}


PRIMARY = {key: METHODS[key] for key in ("dp", "fold_change", "clonetrack_style")}


def run_available(tuning, held_out, *, methods=PRIMARY, target_fpr=0.05):
    """Evaluate on disjoint repertoires already normalized and ordered by time."""
    tuning, held_out = tuple(tuning), tuple(held_out)
    ids = [row["replicate_id"] for row in (*tuning, *held_out)]
    if not tuning or not held_out or len(set(ids)) != len(ids):
        raise ValueError("Expected nonempty cohorts with unique, disjoint replicate IDs")
    if any(not row["labels"] for row in (*tuning, *held_out)):
        raise ValueError("Every repertoire needs a clone evaluation universe")
    null = [row for row in tuning if not any(row["labels"].values())]
    if any("condition" in row for row in tuning):
        null = [row for row in null if row["condition"] in ("null_fixed", "null_ctms")]
    if not null:
        raise ValueError("Tuning cohort needs at least one entirely stable repertoire")
    pair_sizes = Counter(row.get("pair_id", row["replicate_id"]) for row in null)
    output = {}
    for name, (score_repertoire, higher, allowed) in methods.items():
        def aligned(row):
            scores = score_repertoire(row)
            return [scores[clone] for clone in row["labels"]]

        null_scores, weights = [], []
        calibration_rows = []
        for row in null:
            scores = aligned(row)
            calibration_rows.append((row, scores))
            null_scores.extend(scores)
            pair = row.get("pair_id", row["replicate_id"])
            weights.extend([1 / (len(scores) * pair_sizes[pair])] * len(scores))
        threshold, tuning_fpr = calibrate_threshold(
            null_scores, target=target_fpr, higher_is_positive=higher,
            eligible=map(allowed, null_scores), weights=weights
        )
        tie_probability = 1.0
        if name in PRIMARY and threshold is not None:
            boundary = nextafter(threshold, -inf if higher else inf)
            total = sum(weights)
            tie_mass = sum(w for score, w in zip(null_scores, weights) if score == boundary) / total
            tie_probability = min(1.0, max(0.0, (target_fpr - tuning_fpr) / tie_mass))
            threshold = boundary
        def call(score, record, clone):
            if score == threshold and tie_probability < 1 and allowed(score):
                key = repr((name, record["replicate_id"], clone)).encode()
                return int.from_bytes(sha256(key).digest()[:8], "big") / 2**64 < tie_probability
            return predict(score, threshold, higher_is_positive=higher, eligible=allowed(score))

        actual_tuning = sum(
            sum(call(score, row, clone) for clone, score in zip(row["labels"], aligned_scores))
            / (len(aligned_scores) * pair_sizes[row.get("pair_id", row["replicate_id"])])
            for row, aligned_scores in calibration_rows
        ) / len(pair_sizes)
        results = []
        for row in held_out:
            labels = list(row["labels"].values())
            scores = aligned(row)
            calls = [call(score, row, clone) for clone, score in zip(row["labels"], scores)]
            _, area = precision_recall(labels, scores, higher_is_positive=higher)
            results.append(dict(replicate_id=row["replicate_id"], null=not any(labels),
                                prevalence=sum(labels) / len(labels), auprc=area,
                                **detection_metrics(labels, calls)))
            if "preexisting" in row:
                positives = [flag for clone, flag in zip(row["labels"], calls)
                             if row["labels"][clone] and clone in row["preexisting"]]
                results[-1].update(preexisting_tp=sum(positives), preexisting_positive=len(positives))
            if "condition" in row:
                results[-1].update(condition=row["condition"], pair_id=row["pair_id"],
                                   null=row["condition"] in ("null_fixed", "null_ctms"))
        if "condition" in results[0]:
            strata = {condition: [row for row in results if row["condition"] == condition]
                      for condition in sorted({row["condition"] for row in results})}
            if any(len({row["pair_id"] for row in rows}) != len(rows)
                   for rows in strata.values()):
                raise ValueError("Expected one observation per pair within each condition")
        else:
            strata = {
                "null": [row for row in results if row["null"]],
                "signal": [row for row in results if not row["null"]],
            }
        summaries = {
            stratum: {metric: summarize_replicates(row[metric] for row in rows)
                      for metric in ("fpr", "recall", "precision", "f1", "auprc", "prevalence")}
            for stratum, rows in strata.items()
        }
        null_rows = [row for row in results if row["null"] and row["fpr"] is not None]
        null_pair_sizes = Counter(row.get("pair_id", row["replicate_id"]) for row in null_rows)
        null_rate = sum(row["fpr"] / null_pair_sizes[row.get("pair_id", row["replicate_id"])]
                        for row in null_rows)
        output[name] = dict(threshold=threshold, tuning_fpr=actual_tuning, tie_probability=tie_probability,
                            held_out_mean_null_fpr=null_rate / len(null_pair_sizes) if null_pair_sizes else None,
                            replicates=results, summaries=summaries)
    return output


def smoke_cohorts():
    def repertoire(identifier, focal_counts, expanded=False):
        samples = [{"focal": count, "background": 1000 - count} for count in focal_counts]
        return dict(replicate_id=identifier, sample_counts=samples, sample_totals=[1000] * 4,
                    labels={"focal": expanded, "background": False})

    return ([repertoire("tune-stable", [10, 11, 9, 10]),
             repertoire("tune-noisy", [10, 11, 20, 22])],
            [repertoire("test-stable", [10, 9, 10, 11]),
             repertoire("test-step", [10, 10, 60, 62], True)])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--smoke", action="store_true")
    inputs.add_argument("--input", type=Path, help="JSON containing tuning and held_out lists")
    inputs.add_argument("--zip-input", type=Path, nargs=2, metavar=("TRAIN", "TEST"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--methods", nargs="+", choices=tuple(METHODS), default=list(PRIMARY))
    parser.add_argument("--target-fpr", type=float, default=0.05)
    args = parser.parse_args(argv)
    if args.smoke:
        tuning, held_out = smoke_cohorts()
        best, cuts = optimal_partitions([10, 10, 60, 62], [1000] * 4, 5)
        oracle = dict(objective=best, optimal_boundaries=cuts)
    elif args.zip_input:
        from .simulation_zip import read_cohort
        tuning = read_cohort(args.zip_input[0], "train")
        held_out = read_cohort(args.zip_input[1], "test")
        if {row["pair_id"] for row in tuning} & {row["pair_id"] for row in held_out}:
            parser.error("Train and test must have disjoint pair IDs")
        oracle = None
    else:
        cohorts = json.loads(args.input.read_text(encoding="utf-8"))
        tuning, held_out = cohorts["tuning"], cohorts["held_out"]
        oracle = None

    versions = {"python": platform.python_version()}
    for package in ("numpy", "scipy", "matplotlib"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    if "clonetrack" in args.methods:
        try:
            from scipy.stats import binom_test
        except ImportError:
            parser.error("CloneTrack requires scipy.stats.binom_test. Install benchmark requirements or select --methods fold_change.")
    result = dict(smoke=args.smoke, oracle=oracle, versions=versions, target_fpr=args.target_fpr,
                  methods=run_available(tuning, held_out, target_fpr=args.target_fpr,
                                        methods={name: METHODS[name] for name in args.methods}))
    serialized = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(serialized + "\n", encoding="utf-8")
    else:
        print(serialized)


if __name__ == "__main__":
    main()


