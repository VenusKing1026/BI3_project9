import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

from pipeline import fit_clonotype
from cost import pooled_binomial_cost


KEY = ["subject_id", "cdr3_nt", "v_gene", "j_gene"]


def bootstrap_test(counts, totals, positions, penalty, B=1000, rng=None):
    """Global DP test under a constant-frequency null model."""

    T = len(counts)
    p0 = sum(counts) / sum(totals)

    def improvement(y, cps):
        boundaries = [0] + sorted(cps) + [T]
        null = pooled_binomial_cost(sum(y), sum(totals))
        segmented = sum(
            pooled_binomial_cost(sum(y[a:b]), sum(totals[a:b]))
            for a, b in zip(boundaries[:-1], boundaries[1:])
        )
        return null - segmented

    observed = improvement(counts, positions)

    if p0 == 0 or p0 == 1:
        return 1.0

    exceed = 0
    for _ in range(B):
        simulated = rng.binomial(totals, p0).tolist()
        cps, _ = fit_clonotype(simulated, totals, penalty)
        exceed += improvement(simulated, cps) >= observed

    return (exceed + 1) / (B + 1)


def fisher_test(counts, totals, positions):
    """Compare adjacent DP segments at each change point."""

    boundaries = [0] + sorted(positions) + [len(counts)]
    p_values = []

    for left, point, right in zip(
        boundaries[:-2], boundaries[1:-1], boundaries[2:]
    ):
        k1, k2 = sum(counts[left:point]), sum(counts[point:right])
        n1, n2 = sum(totals[left:point]), sum(totals[point:right])

        table = [[k1, n1-k1], [k2, n2-k2]]
        p_values.append(fisher_exact(table, alternative="two-sided").pvalue)

    return p_values


def main():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--dp", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    dp = pd.read_csv(args.dp)

    samples = pd.read_csv(args.dataset / "samples.tsv", sep="\t")
    raw = pd.read_csv(args.dataset / "clonotype_counts.tsv", sep="\t")

    results = []
    fisher_results = []

    for key, group in dp.groupby(KEY, sort=False):
        subject, cdr3, v, j = key

        visits = samples[
            (samples.subject_id == subject) &
            (samples.status == "sampled")
        ].copy()

        clone = raw[
            (raw.cdr3_nt == cdr3) &
            (raw.v_gene == v) &
            (raw.j_gene == j)
        ][["sample_id", "count"]]

        series = visits.merge(clone, on="sample_id", how="left")
        series["count"] = series["count"].fillna(0)
        series = series.sort_values("visit_order")

        counts = series["count"].astype(int).tolist()
        totals = series["sample_total"].astype(int).tolist()
        positions = sorted(group.position.astype(int).tolist())
        penalty = float(group.penalty.iloc[0])

        # Bootstrap: one global p-value per clonotype.
        p_boot = bootstrap_test(
            counts, totals, positions, penalty,
            B=args.draws, rng=rng
        )

        results.append({
            **dict(zip(KEY, key)),
            "bootstrap_p": p_boot
        })

        # Fisher: one p-value per change point.
        for position, p in zip(
            positions, fisher_test(counts, totals, positions)
        ):
            fisher_results.append({
                **dict(zip(KEY, key)),
                "position": position,
                "fisher_p": p
            })

    # Separate BH correction for the two testing families.
    boot = pd.DataFrame(results)
    fisher = pd.DataFrame(fisher_results)

    boot["bootstrap_BH"] = multipletests(
        boot["bootstrap_p"], method="fdr_bh"
    )[1]

    fisher["fisher_BH"] = multipletests(
        fisher["fisher_p"], method="fdr_bh"
    )[1]

    # Save both results together.
    output = fisher.merge(boot, on=KEY, how="left")
    output.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()

"""Run DP and test its candidate change points."""

import argparse
import csv
from math import comb, isfinite
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

from pipeline import CSV_COLUMNS, add_penalty_arguments, fit_clonotype, run_pipeline


def point_gains(positions, length, interval_cost):
    """Measure each boundary's fit gain relative to merging its adjacent segments."""
    boundaries = [0, *positions, length]
    return [
        max(0.0, interval_cost(left, right)
            - interval_cost(left, point) - interval_cost(point, right))
        for left, point, right in zip(boundaries, boundaries[1:], boundaries[2:])
    ]


def bootstrap_p_values(counts, totals, penalty, positions, interval_cost, *, draws, rng):
    """Compare each observed gain to the maximum gain in each null DP fit."""
    observed = np.asarray(point_gains(positions, len(counts), interval_cost))
    frequency = sum(counts) / sum(totals)
    simulated = rng.binomial(totals, frequency, size=(draws, len(totals)))
    exceedances = np.zeros(len(positions), dtype=int)
    for sample in simulated:
        null_counts = sample.tolist()
        null_positions, null_cost = fit_clonotype(null_counts, totals, penalty)
        maximum = max(point_gains(null_positions, len(totals), null_cost), default=0.0)
        exceedances += (maximum >= observed) | np.isclose(
            maximum, observed, rtol=1e-12, atol=1e-12
        )
    return ((exceedances + 1) / (draws + 1)).tolist()


def fisher_p_values(counts, totals, positions):
    """
    Perform one Fisher's exact test for each detected change point.

    Each test compares the two adjacent segments surrounding
    the change point.

    Example:
    positions = [3, 5]

    Segment 1: visits 1-3
    Segment 2: visits 4-5
    Segment 3: visit 6

    Test 1: Segment 1 vs Segment 2
    Test 2: Segment 2 vs Segment 3
    """

    T = len(counts)

    if len(totals) != T:
        raise ValueError("counts and totals must have the same length.")

    positions = sorted(positions)

    boundaries = [0] + positions + [T]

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

        p_values.append(p_value)

    return p_values


def run_statistics(dataset_dir, *, penalty, penalty_mode="fixed", draws=None, seed=0, method="bootstrap"):
    """Return candidate rows with Holm adjustment across all screened clonotypes."""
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_dir", type=Path)
    add_penalty_arguments(parser)
    parser.add_argument("--method", choices=("bootstrap", "fisher"), default="bootstrap")
    parser.add_argument("--draws", type=int, help="Number of null draws for bootstrap")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--output", type=Path, required=True, help="New .csv output file")
    args = parser.parse_args()
    if not isfinite(args.penalty) or args.penalty < 0:
        parser.error("--penalty must be finite and nonnegative")
    if args.method == "bootstrap" and (args.draws is None or args.draws < 1):
        parser.error("bootstrap requires a positive --draws")
    if args.seed < 0:
        parser.error("--seed must be nonnegative")
    if args.output.suffix.lower() != ".csv":
        parser.error("--output must end in .csv")
    if args.output.exists():
        parser.error("--output must be a new file")

    rows = list(run_statistics(
        args.dataset_dir, penalty=args.penalty, penalty_mode=args.penalty_mode,
        draws=args.draws, seed=args.seed, method=args.method
    ))
    p_column = "p_value_fisher_search_adjusted" if args.method == "fisher" else "p_value_global_null"
    with args.output.open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(
            output, fieldnames=[*CSV_COLUMNS, p_column, "p_value_holm"]
        )
        writer.writeheader()
        for row in rows:
            row[p_column] = row.pop("p_value_global_null")
            writer.writerow(row)


if __name__ == "__main__":
    main()
