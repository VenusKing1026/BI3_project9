"""Run binomial change-point detection on a directory of longitudinal TSVs."""

import argparse
import csv
from itertools import accumulate
from math import isfinite
from pathlib import Path

from adaptor import iter_clonotype_series
from cost import get_seg_binomial
from DP import DynamicProgramme


CSV_COLUMNS = [
    "subject_id", "cdr3_nt", "v_gene", "j_gene", "penalty", "n_observations",
    "position", "left_visit", "right_visit",
]


def run_pipeline(dataset_dir: str | Path, *, penalty: float):
    """Yield one result per clonotype, including series with no changes."""
    for key, series in iter_clonotype_series(dataset_dir):
        counts = list(accumulate(series["count"].tolist(), initial=0))
        totals = list(accumulate(series["sample_total"].tolist(), initial=0))

        def segment_cost(_series, start, end):
            cost, _ = get_seg_binomial(counts[end] - counts[start], totals[end] - totals[start])
            return cost

        positions = DynamicProgramme.find_change_point(series, segment_cost, penalty=penalty)
        visits = series["visit_order"].tolist()
        
        yield {
            "subject_id": key[0],
            "cdr3_nt": key[1],
            "v_gene": key[2],
            "j_gene": key[3],
            "penalty": penalty,
            "n_observations": len(visits),
            "change_points": [
                {"position": index, "left_visit": visits[index - 1], "right_visit": visits[index]}
                for index in positions
            ],
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_dir", type=Path)
    parser.add_argument("--penalty", type=float, required=True, help="Cost per change point")
    parser.add_argument("--output", type=Path, required=True, help="New .csv output file")
    args = parser.parse_args()
    if not isfinite(args.penalty) or args.penalty < 0:
        parser.error("--penalty must be finite and nonnegative")

    if args.output.suffix.lower() != ".csv":
        parser.error("--output must end in .csv")

    results = run_pipeline(args.dataset_dir, penalty=args.penalty)
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for result in results:
            points = result.pop("change_points")
            for point in points:
                writer.writerow({**result, **point})


if __name__ == "__main__":
    main()
