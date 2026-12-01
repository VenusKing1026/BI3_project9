"""Run binomial change-point detection on a directory of longitudinal TSVs."""

import argparse
import csv
from functools import partial
from itertools import accumulate
from math import isfinite
from pathlib import Path

from adaptor import iter_clonotype_series
from cost import pooled_binomial_cost
from DP import DynamicProgramme
from penalty import get_penalty_c, get_penalty_log


CSV_COLUMNS = [
    "subject_id", "cdr3_nt", "v_gene", "j_gene", "penalty", "n_observations",
    "position", "left_visit", "right_visit",
]
PENALTY_FUNCTIONS = {"linear": get_penalty_c, "log": get_penalty_log}


def fit_clonotype(counts, totals, penalty):
    """Return the DP boundaries and the cost function for half-open intervals."""
    count_prefix = list(accumulate(counts, initial=0))
    total_prefix = list(accumulate(totals, initial=0))

    def interval_cost(start, end):
        return pooled_binomial_cost(
            count_prefix[end] - count_prefix[start],
            total_prefix[end] - total_prefix[start],
        )

    positions = DynamicProgramme.find_change_point(
        counts, lambda _counts, start, end: interval_cost(start, end), penalty=penalty
    )
    return positions, interval_cost


def run_pipeline(dataset_dir: str | Path, *, penalty: float, penalty_mode="fixed", test_points=None):
    """Yield one result per clonotype, including series with no changes."""
    if penalty_mode != "fixed" and penalty_mode not in PENALTY_FUNCTIONS:
        raise ValueError(f"Unknown penalty mode: {penalty_mode}")

    for key, series in iter_clonotype_series(dataset_dir):
        counts = series["count"].tolist()
        totals = series["sample_total"].tolist()
        penalty_rule = penalty
        effective_penalty = penalty
        if penalty_mode != "fixed":
            # The existing functions return a cumulative penalty. Two segments
            # represent one change point and give the increment used by DP.
            planned_visits = range(series.attrs["planned_visits"])
            penalty_rule = partial(PENALTY_FUNCTIONS[penalty_mode], (0, 1), planned_visits, penalty)
            effective_penalty = penalty_rule()
        positions, interval_cost = fit_clonotype(counts, totals, penalty_rule)
        visits = series["visit_order"].tolist()
        points = [
            {"position": index, "left_visit": visits[index - 1], "right_visit": visits[index]}
            for index in positions
        ]
        if test_points is not None and points:
            p_values = test_points(counts, totals, effective_penalty, positions, interval_cost)
            for point, p_value in zip(points, p_values, strict=True):
                point["p_value_global_null"] = p_value

        yield {
            "subject_id": key[0],
            "cdr3_nt": key[1],
            "v_gene": key[2],
            "j_gene": key[3],
            "penalty": effective_penalty,
            "n_observations": len(visits),
            "change_points": points,
        }


def add_penalty_arguments(parser):
    parser.add_argument("--penalty", type=float, required=True, help="Fixed cost or coefficient c")
    parser.add_argument("--penalty-mode", choices=("fixed", *PENALTY_FUNCTIONS), default="fixed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_dir", type=Path)
    add_penalty_arguments(parser)
    parser.add_argument("--output", type=Path, required=True, help="New .csv output file")
    args = parser.parse_args()
    if not isfinite(args.penalty) or args.penalty < 0:
        parser.error("--penalty must be finite and nonnegative")

    if args.output.suffix.lower() != ".csv":
        parser.error("--output must end in .csv")

    results = run_pipeline(args.dataset_dir, penalty=args.penalty, penalty_mode=args.penalty_mode)
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for result in results:
            points = result.pop("change_points")
            for point in points:
                writer.writerow({**result, **point})


if __name__ == "__main__":
    main()
