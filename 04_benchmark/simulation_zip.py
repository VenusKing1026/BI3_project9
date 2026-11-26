"""Read the team simulation ZIP format directly."""
import csv
from io import TextIOWrapper
from zipfile import ZipFile


def read_cohort(path, split):
    def rows(archive, name):
        with archive.open(name + ".tsv") as source:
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
                                   sample_totals=[], labels={})
        samples = {}
        for row in sorted(rows(archive, "samples"), key=lambda r: int(r["visit_order"])):
            if row["status"] != "sampled":
                if row["status"] != "missing":
                    raise ValueError(f"Unexpected sample status: {row['status']}")
                continue
            record = cohort[row["subject_id"]]
            counts = {}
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

