"""Convert longitudinal clonotype count tables into per-clonotype series."""

from collections.abc import Iterator
from pathlib import Path

import pandas as pd


CLONOTYPE_COLUMNS = ["cdr3_nt", "v_gene", "j_gene"]
SERIES_COLUMNS = ["sample_id", "visit_order", "simulated_day", "count", "sample_total"]


def iter_clonotype_series(
    dataset_dir: str | Path,
) -> Iterator[tuple[tuple[str, str, str, str], pd.DataFrame]]:
    """Yield a (subject_id, cdr3_nt, v_gene, j_gene) key and its visit series.

    Pass a directory containing samples.tsv and clonotype_counts.tsv.
    Each frame contains sampled visits in visit order, with zero counts
    retained and original visit numbers preserved. Its planned_visits attribute
    includes missing visits.
    """
    dataset_dir = Path(dataset_dir)
    visits = pd.read_csv(
        dataset_dir / "samples.tsv",
        sep="\t",
        dtype={"subject_id": str, "sample_id": str, "sample_total": "Int64"},
    )
    if "simulated_day" not in visits:
        visits["simulated_day"] = visits["visit_order"]
    counts = pd.read_csv(
        dataset_dir / "clonotype_counts.tsv",
        sep="\t",
        dtype={"sample_id": str, **dict.fromkeys(CLONOTYPE_COLUMNS, str), "count": "int64"},
    )

    planned_visits = visits.groupby("subject_id", sort=False).size().to_dict()
    sampled_visits = visits.loc[visits["status"].eq("sampled")]
    observations = counts.merge(
        sampled_visits, on="sample_id", how="inner", validate="many_to_one"
    )
    observations = observations.sort_values("visit_order")

    group_columns = ["subject_id", *CLONOTYPE_COLUMNS]
    for key, series in observations.groupby(group_columns, sort=False):
        series = series[SERIES_COLUMNS].reset_index(drop=True)
        series.attrs["planned_visits"] = planned_visits[key[0]]
        yield key, series
