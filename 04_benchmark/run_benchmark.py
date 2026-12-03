"""Benchmark precomputed DP calls against baselines on dev/validation subjects."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from benchmark_functions import detection_metrics, evaluate_baselines, ratio
from data_io import read_cohort, read_dp_calls


def evaluate(predictions, archive, *, holm_alpha=None, bh_alpha=None):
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
    groups = defaultdict(lambda: [0, 0, 0, 0])
    def add(method, condition, counts):
        totals = groups[method, condition]
        for i, k in enumerate(("tp", "fp", "fn", "tn")):
            totals[i] += counts[k]
    for r in valid:
        labels = r["labels"]
        flags = [c in called[r["replicate_id"]] for c in labels]
        add("dp_csv", r["condition"], detection_metrics(labels.values(), flags))
    for m, result in baselines.items():
        for row in result["replicates"]:
            add(m, row["condition"], row)
    for (m, condition), (tp, fp, fn, tn) in groups.items():
        baseline = baselines.get(m, {})
        result = dict(method=m, condition=condition, split="validation", tp=tp, fp=fp, fn=fn, tn=tn,
                   recall=ratio(tp,tp+fn), precision=ratio(tp,tp+fp), endpoint_fpr=ratio(fp,fp+tn),
                   dev_null_fpr=baseline.get("tuning_fpr", target), target_fpr=target,
                   dp_penalty=penalty if m=="dp_csv" else None,
                   threshold=baseline.get("threshold"), tie_probability=baseline.get("tie_probability"))
        for correction, alpha in filters:
            result[f"dp_{correction}_alpha"] = alpha
        yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    correction = parser.add_mutually_exclusive_group()
    correction.add_argument("--holm-alpha", type=float,
                        help="Count only DP cuts with p_value_holm at or below this threshold")
    correction.add_argument("--bh-alpha", type=float,
                            help="Count only DP cuts with p_value_bh at or below this threshold")
    args = parser.parse_args()
    rows = list(evaluate(args.predictions, args.archive, holm_alpha=args.holm_alpha,
                         bh_alpha=args.bh_alpha))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
