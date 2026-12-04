"""Run DP change-point detection and score detected points with Fisher or bootstrap tests."""

import argparse
import csv
from math import comb, isfinite
from pathlib import Path

import numpy as np
from scipy.special import xlogy
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

from pipeline import CSV_COLUMNS, add_penalty_arguments, fit_clonotype, run_pipeline
from cost import pooled_binomial_cost


CLONE_KEY = ("subject_id", "cdr3_nt", "v_gene", "j_gene")


def fisher_p_values(counts, totals, _penalty, positions, _interval_cost):
    """Compare adjacent DP segments and adjust for the change-point search."""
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


def _improvement(counts, totals, positions):
    """Return the reduction in binomial cost at the supplied segmentation."""
    boundaries = [0, *sorted(positions), len(counts)]
    null_cost = pooled_binomial_cost(sum(counts), sum(totals))
    segmented_cost = sum(
        pooled_binomial_cost(sum(counts[left:right]), sum(totals[left:right]))
        for left, right in zip(boundaries[:-1], boundaries[1:])
    )
    return null_cost - segmented_cost


def _batch_dp_improvements(simulated, totals, penalty):
    """Return the DP-selected improvement for each row of simulated counts."""
    batch_size, n_visits = simulated.shape
    dp = np.full((batch_size, n_visits + 1), np.inf)
    segment_counts = np.zeros((batch_size, n_visits + 1), dtype=int)
    dp[:, 0] = -penalty

    for end in range(1, n_visits + 1):
        candidates = []
        for start in range(end):
            successes = simulated[:, start:end].sum(axis=1)
            trials = int(totals[start:end].sum())
            frequency = successes / trials
            cost = -(
                xlogy(successes, frequency)
                + xlogy(trials - successes, 1 - frequency)
            )
            candidates.append(dp[:, start] + cost + penalty)

        candidate_matrix = np.stack(candidates, axis=1)
        best_start = np.argmin(candidate_matrix, axis=1)
        rows = np.arange(batch_size)
        dp[:, end] = candidate_matrix[rows, best_start]
        segment_counts[:, end] = segment_counts[rows, best_start] + 1

    pooled = simulated.sum(axis=1)
    total_trials = int(totals.sum())
    null_cost = -(
        xlogy(pooled, pooled / total_trials)
        + xlogy(total_trials - pooled, 1 - pooled / total_trials)
    )
    segmented_cost = dp[:, n_visits] - penalty * (segment_counts[:, n_visits] - 1)
    return null_cost - segmented_cost


def bootstrap_p_values(draws, rng):
    """Build a global DP test under a constant-frequency binomial null."""
    def test_points(counts, totals, penalty, positions, _interval_cost):
        counts = np.asarray(counts, dtype=int)
        totals = np.asarray(totals, dtype=int)
        observed = _improvement(counts, totals, positions)
        total_successes = int(counts.sum())
        total_trials = int(totals.sum())

        if total_successes == 0 or total_successes == total_trials:
            return [1.0] * len(positions)

        simulated = rng.binomial(
            totals,
            total_successes / total_trials,
            size=(draws, len(totals)),
        )
        simulated_improvements = _batch_dp_improvements(simulated, totals, penalty)
        exceedances = int(np.count_nonzero(simulated_improvements >= observed))
        p_value = (exceedances + 1) / (draws + 1)
        return [p_value] * len(positions)

    return test_points


def run_statistics(dataset_dir, *, penalty, penalty_mode="fixed", method="bootstrap",
                   draws=1000, seed=0):
    """Yield detected points with method-specific p-values and BH correction."""
    rng = np.random.default_rng(seed)
    test_points = (
        fisher_p_values if method == "fisher"
        else bootstrap_p_values(draws, rng)
    )
    rows = []

    for result in run_pipeline(
        dataset_dir, penalty=penalty, penalty_mode=penalty_mode, test_points=test_points
    ):
        points = result.pop("change_points")
        for point in points:
            p_value = point.pop("p_value_global_null")
            rows.append({**result, **point, f"p_value_{method}_search_adjusted": p_value})

    p_column = f"p_value_{method}_search_adjusted"
    if method == "fisher":
        test_keys = list(range(len(rows)))
        test_p_values = [row[p_column] for row in rows]
    else:
        clone_p_values = {}
        for row in rows:
            key = tuple(row[column] for column in CLONE_KEY)
            clone_p_values.setdefault(key, row[p_column])
        test_keys = list(clone_p_values)
        test_p_values = [clone_p_values[key] for key in test_keys]

    if test_p_values:
        adjusted = multipletests(test_p_values, method="fdr_bh")[1]
        if method == "fisher":
            adjusted_by_key = dict(zip(test_keys, adjusted, strict=True))
            for index, row in enumerate(rows):
                row["p_value_bh"] = adjusted_by_key[index]
        else:
            adjusted_by_key = dict(zip(test_keys, adjusted, strict=True))
            for row in rows:
                key = tuple(row[column] for column in CLONE_KEY)
                row["p_value_bh"] = adjusted_by_key[key]

    yield from rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_dir", type=Path)
    add_penalty_arguments(parser)
    parser.add_argument("--method", choices=("fisher", "bootstrap"), default="bootstrap")
    parser.add_argument("--draws", type=int, default=1000, help="Number of bootstrap draws")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--output", type=Path, required=True, help="New .csv output file")
    args = parser.parse_args()

    if not isfinite(args.penalty) or args.penalty < 0:
        parser.error("--penalty must be finite and nonnegative")
    if args.draws < 1:
        parser.error("--draws must be positive")
    if args.seed < 0:
        parser.error("--seed must be nonnegative")
    if args.output.suffix.lower() != ".csv":
        parser.error("--output must end in .csv")
    if args.output.exists():
        parser.error("--output must be a new file")

    rows = list(run_statistics(
        args.dataset_dir,
        penalty=args.penalty,
        penalty_mode=args.penalty_mode,
        method=args.method,
        draws=args.draws,
        seed=args.seed,
    ))
    fieldnames = [*CSV_COLUMNS, f"p_value_{args.method}_search_adjusted", "p_value_bh"]
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Detected change points: {len(rows)}")
    print(f"Results saved to: {args.output}")


if __name__ == "__main__":
    main()
