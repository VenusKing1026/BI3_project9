"""Benchmark precomputed DP calls against baselines on dev/validation subjects."""
import argparse
import csv
import importlib.util
import re
from functools import partial
from collections import defaultdict
from pathlib import Path

from benchmark_functions import (
    METHODS, adjacent_scores, detection_metrics, dp_fit, evaluate_baselines,
    ratio, raw_fisher, time_stage, verify_dp,
)
from data_io import read_cohort, read_dp_calls, read_truth_visits

FIXED_FC_THRESHOLD = 2.0
METHOD_ORDER = ("dp_csv", "clonetrack_style", "adjacent_fc_fixed", "adjacent_fc")
DP_FILENAME = re.compile(r"train_(fisher|bootstrap_b\d+)_(linear|log)_c(\d+(?:p\d+)?)\.csv")


def select_dp_candidate(directory, cohort, bh_alpha):
    """Rank DP candidates on dev mixed_ctms, with pure-null FPR as a tie-break."""
    dev = [row for row in cohort if row["replicate_id"].startswith("dev_")]
    signal = [row for row in dev if row["condition"] == "mixed_ctms"]
    null = [row for row in dev if row["condition"] in ("null_fixed", "null_ctms")]
    positives = sum(sum(row["labels"].values()) for row in signal)
    null_n = sum(len(row["labels"]) for row in null)
    if not positives or not null_n:
        raise ValueError("DP selection requires dev mixed_ctms positives and dev pure-null clones")

    candidates = []
    for path in sorted(directory.glob("train_*.csv")):
        match = DP_FILENAME.fullmatch(path.name)
        if match is None:
            continue
        test, mode, coefficient = match.groups()
        calls, penalty = read_dp_calls(path, cohort, [("bh", bh_alpha)])
        null_fp = sum(len(calls[row["replicate_id"]]) for row in null)
        tp = sum(sum(row["labels"][clone] for clone in calls[row["replicate_id"]])
                 for row in signal)
        predicted = sum(len(calls[row["replicate_id"]]) for row in signal)
        candidates.append(dict(
            file=path.name, test=test, penalty_mode=mode, c=float(coefficient.replace("p", ".")),
            penalty=penalty, bh_alpha=bh_alpha, dev_null_fp=null_fp, dev_null_n=null_n,
            dev_fpr=null_fp / null_n, tp=tp, fp=predicted - tp, fn=positives - tp,
            positives=positives, recall=tp / positives, precision=ratio(tp, predicted),
            f1=2 * tp / (positives + predicted),
        ))
    if not candidates:
        raise ValueError(f"No DP candidate files matching {DP_FILENAME.pattern} in {directory}")
    candidates.sort(key=lambda row: (-row["f1"], -(row["precision"] or 0),
                                     row["dev_fpr"], row["test"] != "fisher", row["file"]))
    for index, row in enumerate(candidates):
        row["selected"] = index == 0
    return directory / candidates[0]["file"], candidates


def fixed_fc_calls(record):
    return [any(score >= FIXED_FC_THRESHOLD for _, score in adjacent_scores(record, clone))
            for clone in record["labels"]]


def evaluate(predictions, archive, *, holm_alpha=None, bh_alpha=None, dp_source=None, repeats=5, artifacts=None):
    filters = [(name, alpha) for name, alpha in (("holm", holm_alpha), ("bh", bh_alpha))
               if alpha is not None]
    if len(filters) > 1 or any(not 0 < alpha < 1 for _, alpha in filters):
        raise ValueError("Select at most one correction and an alpha strictly between 0 and 1")
    cohort = read_cohort(archive, "train")
    called, penalty = read_dp_calls(predictions, cohort, filters)
    dev = [r for r in cohort if r["replicate_id"].startswith("dev_")]
    valid = [r for r in cohort if r["replicate_id"].startswith("validation_")]
    if not dev or not valid or len(dev)+len(valid) != len(cohort):
        raise ValueError("Expected development and validation subjects")
    null = [r for r in dev if r["condition"] in ("null_fixed", "null_ctms")]
    target = sum(len(called[r["replicate_id"]]) / len(r["labels"]) for r in null) / len(null)
    baselines = evaluate_baselines(dev, valid, target)
    baselines["adjacent_fc_fixed"] = dict(
        threshold=FIXED_FC_THRESHOLD, tie_probability=1.0,
        tuning_fpr=sum(sum(fixed_fc_calls(row)) / len(row["labels"])
                       for row in null) / len(null),
    )
    truth = read_truth_visits(archive)
    localization = defaultdict(list)

    def add_locations(method, subject, condition, first_visits):
        errors = localization[method, condition]
        for clone, visit in first_visits.items():
            actual = truth.get((subject, clone))
            if actual is not None:
                errors.append(abs(visit - actual))

    if dp_source is not None:
        write_dp_checks(dp_source, valid, penalty, repeats, artifacts)

    groups = defaultdict(lambda: [0, 0, 0, 0])
    def add(method, condition, counts):
        totals = groups[method, condition]
        for i, k in enumerate(("tp", "fp", "fn", "tn")):
            totals[i] += counts[k]
    for r in valid:
        labels = r["labels"]
        flags = [c in called[r["replicate_id"]] for c in labels]
        add("dp_csv", r["condition"], detection_metrics(labels.values(), flags))
        add_locations("dp_csv", r["replicate_id"], r["condition"],
                      {clone: visit for clone, visit in called[r["replicate_id"]].items() if labels[clone]})
        fixed_visits = {}
        for clone, positive in labels.items():
            if positive:
                visit = next((visit for visit, score in adjacent_scores(r, clone)
                              if score >= FIXED_FC_THRESHOLD), None)
                if visit is not None:
                    fixed_visits[clone] = visit
        add_locations("adjacent_fc_fixed", r["replicate_id"], r["condition"], fixed_visits)
        add("adjacent_fc_fixed", r["condition"],
            detection_metrics(labels.values(), fixed_fc_calls(r)))
    for m, result in baselines.items():
        for row in result.get("replicates", ()):
            add(m, row["condition"], row)
            add_locations(m, row["subject"], row["condition"], row["first_visit"])
    ordered_groups = sorted(groups.items(), key=lambda group: METHOD_ORDER.index(group[0][0]))
    for (m, condition), (tp, fp, fn, tn) in ordered_groups:
        baseline = baselines.get(m, {})
        result = dict(method=m, condition=condition, split="validation", tp=tp, fp=fp, fn=fn, tn=tn,
                   recall=ratio(tp,tp+fn), precision=ratio(tp,tp+fp), endpoint_fpr=ratio(fp,fp+tn),
                   dev_null_fpr=baseline.get("tuning_fpr", target), target_fpr=target,
                   dp_penalty=penalty if m=="dp_csv" else None,
                   f1=ratio(2*tp,2*tp+fp+fn),
                   localization_n=len(localization[m, condition]),
                   localization_mae_visits=ratio(sum(localization[m, condition]), len(localization[m, condition])),
                   localization_kind="detection_visit_proxy" if m=="clonetrack_style" else "first_boundary",
                   threshold=baseline.get("threshold"), tie_probability=baseline.get("tie_probability"))
        for correction, alpha in filters:
            result[f"dp_{correction}_alpha"] = alpha
        yield result


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def write_dp_checks(dp_source, validation, penalty, repeats, artifacts):
    spec = importlib.util.spec_from_file_location("team_dp_source", dp_source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    fit = partial(dp_fit, module.DynamicProgramme.find_change_point)
    checks = verify_dp(fit)
    write_csv(artifacts / "dp_brute_force_validation.csv", checks)
    if not all(row["objective_agrees"] and row["boundaries_optimal"] for row in checks):
        raise ValueError("DP failed brute-force validation")

    subjects = [row for row in validation if row["condition"] == "mixed_ctms"]
    if not subjects:
        raise ValueError("Runtime comparison needs mixed_ctms validation subjects")

    def score_dp():
        return [
            fit([sample[clone] for sample in row["sample_counts"]], row["sample_totals"], penalty)[1]
            for row in subjects for clone in row["labels"]
        ]

    timings = []
    for method, stage in (("dp_csv", "candidate_search"),
                          ("adjacent_fc", "scoring"), ("clonetrack_style", "scoring")):
        def operation():
            if method == "dp_csv":
                return score_dp()
            if method == "clonetrack_style":
                raw_fisher.cache_clear()
            scorer, _, _ = METHODS[method]
            return [scorer(row) for row in subjects]

        timings.append(dict(method=method, measured_stage=stage,
                            subjects=len(subjects), clones=sum(len(r["labels"]) for r in subjects),
                            **time_stage(operation, repeats=repeats, measure_memory=True)))
    write_csv(artifacts / "benchmark_runtime_memory.csv", timings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path,
                        help="One DP predictions CSV or a directory of DP candidate CSVs")
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    correction = parser.add_mutually_exclusive_group()
    correction.add_argument("--holm-alpha", type=float,
                        help="Count only DP cuts with p_value_holm at or below this threshold")
    correction.add_argument("--bh-alpha", type=float,
                            help="Count only DP cuts with p_value_bh at or below this threshold")
    parser.add_argument("--dp-source", type=Path,
                        help="Team DP.py used for brute-force checks and runtime/memory profiling")
    parser.add_argument("--repeats", type=int, default=5, help="Number of timed repetitions")
    args = parser.parse_args()
    predictions = args.predictions
    if predictions.is_dir():
        if args.bh_alpha is None or not 0 < args.bh_alpha < 1:
            parser.error("Candidate directory selection requires --bh-alpha between 0 and 1")
        cohort = read_cohort(args.archive, "train")
        predictions, candidates = select_dp_candidate(predictions, cohort, args.bh_alpha)
        write_csv(args.output.with_name("dev_candidates.csv"), candidates)
        print(f"Selected {predictions.name} from {len(candidates)} DP candidates")
    rows = list(evaluate(predictions, args.archive, holm_alpha=args.holm_alpha,
                         bh_alpha=args.bh_alpha, dp_source=args.dp_source,
                         repeats=args.repeats, artifacts=args.output.parent))
    write_csv(args.output, rows)
