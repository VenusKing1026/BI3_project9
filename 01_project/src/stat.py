"""Run DP and test its candidate change points."""

import argparse
import csv
from math import comb, isfinite
from pathlib import Path

from scipy.stats import false_discovery_control, fisher_exact

from pipeline import CSV_COLUMNS, add_penalty_arguments, run_pipeline


def fisher_p_values(counts, totals, positions):
    """
    Perform one Fisher's exact test for each detected change point.

    Each test compares the two adjacent segments surrounding
    the change point.

    Example:
        positions = [3, 4]
        Segment 1: visits 1-3
        Segment 2: visit 4
        Segment 3: visits 5-6

        Test 1: Segment 1 vs Segment 2
        Test 2: Segment 2 vs Segment 3
    """

    T = len(counts)

    if len(totals) != T:
        raise ValueError("counts and totals must have the same length.")

    positions = sorted(positions)

    boundaries = [0] + positions + [T]

    comparisons = comb(T + 1, 3)
    p_values = []

    for i in range(len(positions)):

        # Segment immediately before the change point.
        left = boundaries[i]
        point = boundaries[i + 1]

        # Segment immediately after the change point.
        right = boundaries[i + 2]

        # Aggregate target clonotype counts.
        left_count = sum(counts[left:point])
        right_count = sum(counts[point:right])

        # Aggregate sequencing depths.
        left_total = sum(totals[left:point])
        right_total = sum(totals[point:right])

        # Counts of all other clonotypes.
        left_other = left_total - left_count
        right_other = right_total - right_count

        # Construct the 2 x 2 contingency table.
        table = [
            [left_count, left_other],
            [right_count, right_other]
        ]

        # Perform two-sided Fisher's exact test.
        p_value = fisher_exact(
            table,
            alternative="two-sided"
        ).pvalue

        p_values.append(min(1.0, comparisons * p_value))

    return p_values


def run_statistics(dataset_dir, *, penalty, penalty_mode="fixed"):
    """Apply BH to all Fisher candidate points after DP search adjustment."""
    def test_points(counts, totals, _penalty, positions, _interval_cost):
        return fisher_p_values(counts, totals, positions)

    rows = []
    for result in run_pipeline(
        dataset_dir, penalty=penalty, penalty_mode=penalty_mode, test_points=test_points
    ):
        points = result.pop("change_points")
        for point in points:
            p_value = point.pop("p_value_global_null")
            rows.append({**result, **point, "p_value_fisher_search_adjusted": p_value})

    p_values = [row["p_value_fisher_search_adjusted"] for row in rows]
    adjusted = false_discovery_control(p_values, method="bh")
    for row, p_value in zip(rows, adjusted, strict=True):
        yield {**row, "p_value_bh": p_value}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_dir", type=Path)
    add_penalty_arguments(parser)
    parser.add_argument("--method", choices=("fisher",), default="fisher")
    parser.add_argument("--output", type=Path, required=True, help="New .csv output file")
    args = parser.parse_args()
    if not isfinite(args.penalty) or args.penalty < 0:
        parser.error("--penalty must be finite and nonnegative")
    if args.output.suffix.lower() != ".csv":
        parser.error("--output must end in .csv")
    if args.output.exists():
        parser.error("--output must be a new file")

    rows = list(run_statistics(
        args.dataset_dir, penalty=args.penalty, penalty_mode=args.penalty_mode
    ))
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(
            output, fieldnames=[*CSV_COLUMNS, "p_value_fisher_search_adjusted", "p_value_bh"]
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
