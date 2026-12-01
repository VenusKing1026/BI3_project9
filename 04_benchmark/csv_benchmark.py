"""Benchmark precomputed DP calls against baselines on dev/validation subjects."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from .evaluate import detection_metrics
from .run_benchmark import METHODS, run_available
from .simulation_zip import read_cohort


def evaluate(predictions, archive):
    cohort = read_cohort(archive, "train")
    by_id = {row["replicate_id"]: row for row in cohort}
    called = defaultdict(set)
    penalties = set()
    seen = set()
    with open(predictions, encoding="utf-8-sig", newline="") as source:
        for cut in csv.DictReader(source):
            subject = cut["subject_id"]
            clone = tuple(cut[k] for k in ("cdr3_nt", "v_gene", "j_gene"))
            record = by_id[subject]
            if clone not in record["labels"] or int(cut["n_observations"]) != len(record["sample_totals"]):
                raise ValueError(f"Prediction does not match truth: {subject}, {clone}")
            key = subject, clone, int(cut["position"])
            if key in seen:
                raise ValueError(f"Duplicate cut: {key}")
            seen.add(key)
            penalties.add(float(cut["penalty"]))
            called[subject].add(clone)
    if len(penalties) != 1:
        raise ValueError("Expected a single fixed penalty in the prediction file")
    dev = [r for r in cohort if r["replicate_id"].startswith("dev_")]
    valid = [r for r in cohort if r["replicate_id"].startswith("validation_")]
    if not dev or not valid or len(dev)+len(valid) != len(cohort):
        raise ValueError("Expected development and validation subjects")
    null = [r for r in dev if r["condition"] in ("null_fixed", "null_ctms")]
    target = sum(len(called[r["replicate_id"]]) / len(r["labels"]) for r in null) / len(null)
    baselines = run_available(dev, valid, target_fpr=target,
                              methods={m: METHODS[m] for m in ("fold_change", "clonetrack_style")})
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
    def ratio(a, b):
        return a/b if b else None
    for (m, condition), (tp, fp, fn, tn) in groups.items():
        baseline = baselines.get(m, {})
        yield dict(method=m, condition=condition, split="validation", tp=tp, fp=fp, fn=fn, tn=tn,
                   recall=ratio(tp,tp+fn), precision=ratio(tp,tp+fp), endpoint_fpr=ratio(fp,fp+tn),
                   dev_null_fpr=baseline.get("tuning_fpr", target), target_fpr=target,
                   dp_penalty=next(iter(penalties)) if m=="dp_csv" else None,
                   threshold=baseline.get("threshold"), tie_probability=baseline.get("tie_probability"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = list(evaluate(args.predictions, args.archive))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
