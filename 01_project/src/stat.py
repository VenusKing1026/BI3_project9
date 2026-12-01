"""Run DP and test its candidate change points."""

import argparse
import csv
from math import comb, isfinite
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control, fisher_exact

from pipeline import CSV_COLUMNS, add_penalty_arguments, fit_clonotype, run_pipeline


def point_gains(positions, length, interval_cost):
    """Measure each boundary's fit gain relative to merging its adjacent segments."""
    boundaries = [0, *positions, length]
    return [
        max(0.0, interval_cost(left, right)
            - interval_cost(left, point) - interval_cost(point, right))
        for left, point, right in zip(boundaries, boundaries[1:], boundaries[2:])
    ]




def fisher_p_values(counts, totals, positions):
    """Test adjacent segments and account for every possible boundary triple."""
    boundaries = [0, *positions, len(counts)]
    comparisons = comb(len(counts) + 1, 3)
    p_values = []
    for left, point, right in zip(boundaries, boundaries[1:], boundaries[2:]):
        left_count = sum(counts[left:point])
        right_count = sum(counts[point:right])
        table = [
            [left_count, sum(totals[left:point]) - left_count],
            [right_count, sum(totals[point:right]) - right_count],
        ]
        raw = fisher_exact(table, alternative="two-sided").pvalue
        p_values.append(min(1.0, comparisons * raw))
    return p_values


def run_statistics(dataset_dir, *, penalty, penalty_mode="fixed", draws=None, seed=0, method="bootstrap"):
    """Return candidate rows with BH for Fisher or Holm for bootstrap."""
    if method == "bootstrap" and (draws is None or draws < 1):
        raise ValueError("bootstrap requires positive draws")
    rng = np.random.default_rng(seed)

    def test_points(counts, totals, penalty, positions, interval_cost):
        if method == "fisher":
            return fisher_p_values(counts, totals, positions)
        return bootstrap_p_values(
            counts, totals, penalty, positions, interval_cost, draws=draws, rng=rng
        )

    candidates = []
    family_size = 0
    for result in run_pipeline(
        dataset_dir, penalty=penalty, penalty_mode=penalty_mode, test_points=test_points
    ):
        family_size += 1
        points = result.pop("change_points")
        if points:
            candidates.append((result, points))

    if method == "fisher":
        rows = [{**result, **point} for result, points in candidates for point in points]
        p_values = [row.pop("p_value_global_null") for row in rows]
        for row, p_value, adjusted in zip(
            rows, p_values, false_discovery_control(p_values, method="bh"), strict=True
        ):
            row["p_value_fisher_search_adjusted"] = p_value
            row["p_value_bh"] = adjusted
            yield row
        return

    # The smallest per-point p is the clone's maximum-statistic p.
    # Clones with no candidates have p=1 and still count in the family.
    order = sorted(
        range(len(candidates)),
        key=lambda index: min(point["p_value_global_null"] for point in candidates[index][1]),
    )
    previous = 0.0
    for rank, index in enumerate(order):
        _, points = candidates[index]
        multiplier = family_size - rank
        floor = previous
        for point in points:
            scaled = multiplier * point["p_value_global_null"]
            point["p_value_holm"] = min(1.0, max(floor, scaled))
        previous = min(point["p_value_holm"] for point in points)

    for result, points in candidates:
        for point in points:
            yield {**result, **point}

