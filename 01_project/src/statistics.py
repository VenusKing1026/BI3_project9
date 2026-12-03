"""Parametric bootstrap test for DP-detected clonotypes only."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from pipeline import fit_clonotype
from cost import pooled_binomial_cost


CLONE_KEY = ["subject_id", "cdr3_nt", "v_gene", "j_gene"]


def load_target_series(dataset_dir, dp_results):
    """Load complete sampled-visit series for clonotypes in the DP results."""

    dataset_dir = Path(dataset_dir)

    samples = pd.read_csv(
        dataset_dir / "samples.tsv",
        sep="\t",
        dtype={"subject_id": str, "sample_id": str}
    )

    counts_table = pd.read_csv(
        dataset_dir / "clonotype_counts.tsv",
        sep="\t",
        dtype={
            "sample_id": str,
            "cdr3_nt": str,
            "v_gene": str,
            "j_gene": str
        }
    )

    sampled = samples.loc[
        samples["status"] == "sampled"
    ].copy()

    results = {}

    for key, group in dp_results.groupby(CLONE_KEY, sort=False):

        subject_id, cdr3_nt, v_gene, j_gene = key

        subject_visits = sampled.loc[
            sampled["subject_id"] == subject_id
        ].copy()

        clone_counts = counts_table.loc[
            (counts_table["cdr3_nt"] == cdr3_nt)
            & (counts_table["v_gene"] == v_gene)
            & (counts_table["j_gene"] == j_gene)
        ]

        clone_counts = clone_counts[
            ["sample_id", "count"]
        ]

        series = subject_visits.merge(
            clone_counts,
            on="sample_id",
            how="left",
            validate="one_to_one"
        )

        # A missing count at a sequenced visit means zero.
        series["count"] = series["count"].fillna(0).astype(int)

        series = series.sort_values(
            "visit_order"
        ).reset_index(drop=True)

        if series.empty:
            continue

        results[key] = {
            "counts": series["count"].to_numpy(dtype=int),
            "totals": series["sample_total"].to_numpy(dtype=int),
            "positions": sorted(group["position"].astype(int).tolist()),
            "penalty": float(group["penalty"].iloc[0])
        }

    return results


def calculate_improvement(counts, totals, positions):
    """Calculate improvement over the no-change model."""

    T = len(counts)
    boundaries = [0] + sorted(positions) + [T]

    null_cost = pooled_binomial_cost(
        sum(counts),
        sum(totals)
    )

    segmented_cost = sum(
        pooled_binomial_cost(
            sum(counts[left:right]),
            sum(totals[left:right])
        )
        for left, right in zip(boundaries[:-1], boundaries[1:])
    )

    return null_cost - segmented_cost


def bootstrap_p_value(counts, totals, positions, penalty, B, rng):
    """Test one clonotype under a constant-frequency null model."""

    counts = np.asarray(counts, dtype=int)
    totals = np.asarray(totals, dtype=int)

    T = len(counts)

    if len(totals) != T:
        raise ValueError("Counts and depths have different lengths.")

    if np.any(totals <= 0):
        raise ValueError("Sequencing depths must be positive.")

    if np.any(counts < 0) or np.any(counts > totals):
        raise ValueError("Invalid clonotype counts.")

    if any(p <= 0 or p >= T for p in positions):
        raise ValueError("Invalid change-point position.")

    # Constant clonotype frequency under the null hypothesis.
    p0 = counts.sum() / totals.sum()

    # Observed improvement.
    observed = calculate_improvement(
        counts, totals, positions
    )

    # No variation is possible under these boundary cases.
    if p0 == 0 or p0 == 1:
        return 1.0, observed

    exceedances = 0

    for _ in range(B):

        # Generate data under the constant-frequency null model.
        simulated_counts = rng.binomial(
            n=totals,
            p=p0
        )

        # Re-run the original DP algorithm.
        simulated_positions, _ = fit_clonotype(
            simulated_counts.tolist(),
            totals.tolist(),
            penalty
        )

        simulated_improvement = calculate_improvement(
            simulated_counts,
            totals,
            simulated_positions
        )

        if simulated_improvement >= observed:
            exceedances += 1

    # Empirical p-value with the plus-one correction.
    p_value = (exceedances + 1) / (B + 1)

    return p_value, observed


def main():

    parser = argparse.ArgumentParser(
        description="Bootstrap significance test for DP-detected clonotypes."
    )

    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--dp", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=0)

    args = parser.parse_args()

    if args.draws < 1:
        parser.error("--draws must be positive.")

    if args.seed < 0:
        parser.error("--seed must be nonnegative.")

    if args.output.exists():
        parser.error("Output file already exists.")

    # Read DP results.
    dp_results = pd.read_csv(args.dp)

    required = CLONE_KEY + [
        "penalty", "position"
    ]

    if not set(required).issubset(dp_results.columns):
        parser.error("The DP CSV is missing required columns.")

    if dp_results.empty:
        parser.error("The DP CSV contains no detected change points.")

    rng = np.random.default_rng(args.seed)

    # Load only clonotypes appearing in the DP results.
    target_series = load_target_series(
        args.dataset,
        dp_results
    )

    output = []

    for key, data in target_series.items():

        counts = data["counts"]
        totals = data["totals"]
        positions = data["positions"]
        penalty = data["penalty"]

        p_value, improvement = bootstrap_p_value(
            counts,
            totals,
            positions,
            penalty,
            args.draws,
            rng
        )

        output.append({
            "subject_id": key[0],
            "cdr3_nt": key[1],
            "v_gene": key[2],
            "j_gene": key[3],
            "n_observations": len(counts),
            "n_change_points": len(positions),
            "penalty": penalty,
            "observed_improvement": improvement,
            "p_value": p_value
        })

    results = pd.DataFrame(output)

    if results.empty:
        parser.error("No matching clonotypes were found.")

    # BH correction across tested clonotypes.
    reject, adjusted_p, _, _ = multipletests(
        results["p_value"],
        alpha=0.05,
        method="fdr_bh"
    )

    results["adjusted_p_value"] = adjusted_p
    results["significant"] = reject

    results.to_csv(args.output, index=False)

    print(f"Tested clonotypes: {len(results)}")
    print(f"Significant clonotypes: {reject.sum()}")
    print(f"Results saved to: {args.output}")


if __name__ == "__main__":
    main()
