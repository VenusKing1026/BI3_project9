"""Run binomial change-point detection on a directory of longitudinal TSVs."""

import argparse
import csv
from functools import partial
from itertools import accumulate
from math import comb, isfinite
from pathlib import Path

from adaptor import iter_clonotype_series
from cost import pooled_binomial_cost
from DP import DynamicProgramme
from penalty import get_penalty_c, get_penalty_log


CSV_COLUMNS = [
    "subject_id", "cdr3_nt", "v_gene", "j_gene", "penalty", "n_observations",
    "position", "left_visit", "right_visit", "log2_fold_change",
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


def fisher_p_values(counts, totals, _penalty, positions, _interval_cost):
    """Compare adjacent DP segments and adjust for the change-point search."""
    from scipy.stats import fisher_exact

    boundaries = [0, *sorted(positions), len(counts)]
    comparisons = comb(len(counts) + 1, 3)
    p_values = []

    for left, point, right in zip(boundaries[:-2], boundaries[1:-1], boundaries[2:]):
        left_count, right_count = sum(counts[left:point]), sum(counts[point:right])
        left_total, right_total = sum(totals[left:point]), sum(totals[point:right])
        table = [
            [left_count, left_total - left_count],
            [right_count, right_total - right_count],
        ]
        raw_p = fisher_exact(table, alternative="two-sided").pvalue
        p_values.append(min(1.0, comparisons * raw_p))

    return p_values


def iter_pipeline_results(dataset_dir: str | Path, *, penalty: float, penalty_mode="fixed", test_points=None):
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
            {
                "position": index,
                "left_visit": visits[index - 1],
                "right_visit": visits[index],
                "log2_fold_change": DynamicProgramme.log2_fold_change(
                    counts[index - 1], totals[index - 1], counts[index], totals[index]
                ),
            }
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
            "trajectory": series,
        }


def run_pipeline(dataset_dir: str | Path, *, penalty: float, penalty_mode="fixed",
                 output=None):
    """Return clone trajectories and Fisher-tested change points, optionally writing CSV."""
    from statsmodels.stats.multitest import multipletests

    if output is not None:
        output = Path(output)
        if output.suffix.lower() != ".csv":
            raise ValueError("output must end in .csv")
        if output.exists():
            raise FileExistsError(output)

    results = list(iter_pipeline_results(
        dataset_dir, penalty=penalty, penalty_mode=penalty_mode, test_points=fisher_p_values
    ))
    points = [point for result in results for point in result["change_points"]]
    if points:
        adjusted = multipletests(
            [point["p_value_global_null"] for point in points], method="fdr_bh"
        )[1]
        for point, p_value in zip(points, adjusted, strict=True):
            point["p_value_fisher_search_adjusted"] = point.pop("p_value_global_null")
            point["p_value_bh"] = float(p_value)

    if output is not None:
        fields = [*CSV_COLUMNS, "p_value_fisher_search_adjusted", "p_value_bh"]
        with output.open("x", encoding="utf-8", newline="") as destination:
            writer = csv.DictWriter(destination, fieldnames=fields)
            writer.writeheader()
            for result in results:
                metadata = {key: value for key, value in result.items()
                            if key not in ("change_points", "trajectory")}
                for point in result["change_points"]:
                    writer.writerow({**metadata, **point})
    return results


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

    run_pipeline(
        args.dataset_dir, penalty=args.penalty, penalty_mode=args.penalty_mode, output=args.output
    )


if __name__ == "__main__":
    main()
