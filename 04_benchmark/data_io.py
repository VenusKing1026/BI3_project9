"""Read the team simulation ZIP format directly."""
from collections import defaultdict
from math import isfinite
import csv
from io import TextIOWrapper
from zipfile import ZipFile


def read_cohort(path, split):
    def rows(archive, name):
        filename = name + ".tsv"
        if filename not in archive.namelist():
            filename = f"simulated data/{split}/{filename}"
        with archive.open(filename) as source:
            yield from csv.DictReader(TextIOWrapper(source, encoding="utf-8-sig"), delimiter="\t")

    with ZipFile(path) as archive:
        manifest = list(rows(archive, "benchmark_manifest"))
        cohort = {}
        for row in manifest:
            subject = row["subject_id"]
            if row["split"] != split or subject in cohort:
                raise ValueError(f"Unexpected split or duplicate subject: {subject}")
            cohort[subject] = dict(replicate_id=subject, condition=row["condition"],
                                   pair_id=row["pair_id"], sample_counts=[],
                                   sample_totals=[], labels={}, preexisting=set(), planned_visits=0)
        samples = {}
        for row in sorted(rows(archive, "samples"), key=lambda r: int(r["visit_order"])):
            cohort[row["subject_id"]]["planned_visits"] += 1
            if row["status"] != "sampled":
                if row["status"] != "missing":
                    raise ValueError(f"Unexpected sample status: {row['status']}")
                continue
            record = cohort[row["subject_id"]]
            counts = {}
            record.setdefault("observed_visits", []).append(int(row["visit_order"]))
            samples[row["sample_id"]] = counts
            record["sample_counts"].append(counts)
            record["sample_totals"].append(int(row["sample_total"]))
        for row in rows(archive, "clonotype_counts"):
            clone = (row["cdr3_nt"], row["v_gene"], row["j_gene"])
            samples[row["sample_id"]][clone] = int(row["count"])
        for row in rows(archive, "truth"):
            # The scenario label is constant over a clone's planned visits.
            if row["visit_order"] != "1":
                continue
            clone = (row["cdr3_nt"], row["v_gene"], row["j_gene"])
            if float(row["true_frequency"]) > 0:
                cohort[row["subject_id"]]["preexisting"].add(clone)
            cohort[row["subject_id"]]["labels"][clone] = row["scenario"] == "sustained_up"

    for row in manifest:
        record = cohort[row["subject_id"]]
        labels = record["labels"]
        if len(labels) != int(row["clone_count"]) or not record["sample_counts"]:
            raise ValueError(f"Incomplete repertoire for {row['subject_id']}")
        for counts, total in zip(record["sample_counts"], record["sample_totals"]):
            if counts.keys() != labels.keys() or sum(counts.values()) != total:
                raise ValueError(f"Count or depth mismatch for {row['subject_id']}")
    return list(cohort.values())




def read_dp_calls(predictions, cohort, filters):
    """Read candidate cuts and return clone-level calls and the fixed penalty."""
    by_id = {row["replicate_id"]: row for row in cohort}
    called = defaultdict(dict)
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
            if filters:
                correction, alpha = filters[0]
                p_value = float(cut[f"p_value_{correction}"])
                if not isfinite(p_value) or not 0 <= p_value <= 1:
                    raise ValueError(f"Invalid {correction} p-value for {key}")
                if p_value > alpha:
                    continue
            visit = int(cut["right_visit"])
            called[subject][clone] = min(visit, called[subject].get(clone, visit))
    if len(penalties) != 1:
        raise ValueError("Expected a single fixed penalty in the prediction file")
    return called, penalties.pop()


def read_truth_visits(path):
    """Read the first observable change from the optional localization truth table."""
    with ZipFile(path) as archive:
        for name in ("change_points.tsv", "simulated data/train/change_points.tsv"):
            if name in archive.namelist():
                break
        else:
            return {}
        visits = {}
        with archive.open(name) as source:
            for row in csv.DictReader(TextIOWrapper(source, encoding="utf-8-sig"), delimiter="\t"):
                if row["status"] == "observable_net_change":
                    clone = tuple(row[k] for k in ("cdr3_nt", "v_gene", "j_gene"))
                    key = row["subject_id"], clone
                    visit = int(row["right_visit"])
                    visits[key] = min(visit, visits.get(key, visit))
        return visits
