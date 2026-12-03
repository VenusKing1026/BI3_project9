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
