import numpy as np
import pandas as pd

from cost import segment_cost
from statsmodels.stats.multitest import multipletests


def calculate_improvement(tcr, change_points):
    """
    Calculate improvement of the segmented model over
    the no-change model.

    Larger values indicate a better segmented fit.
    """

    T = len(tcr)

    # Cost under the null model: one segment, no change point.
    null_cost = segment_cost(tcr, 0, T)

    # Calculate total unpenalized cost of DP segments.
    boundaries = [0] + sorted(change_points) + [T]

    segmented_cost = sum(
        segment_cost(tcr, boundaries[i], boundaries[i + 1])
        for i in range(len(boundaries) - 1)
    )

    return null_cost - segmented_cost


def calculate_clone_pvalue(
    tcr,
    find_change_point,
    c,
    B=1000,
    random_state=None
):
    """
    Calculate one global p-value for one clonotype
    using parametric bootstrap under the no-change null model.

    Required columns:
        count
        sample_total

    find_change_point:
        Function that runs DP and returns a list of change points.

    c:
        Previously calibrated penalty coefficient.

    B:
        Number of bootstrap simulations.
    """

    rng = np.random.default_rng(random_state)

    tcr = tcr.copy().reset_index(drop=True)

    # Keep only visits where sequencing was performed.
    observed = tcr["sample_total"].notna()

    if not observed.any():
        return np.nan

    counts = tcr.loc[observed, "count"].to_numpy(dtype=float)
    depths = tcr.loc[observed, "sample_total"].to_numpy(dtype=float)

    if np.isnan(counts).any():
        raise ValueError("A sequenced visit has a missing count.")

    if (depths <= 0).any():
        raise ValueError("Sequencing depths must be positive.")

    # Pooled frequency under the null hypothesis.
    p0 = counts.sum() / depths.sum()

    # If the clonotype is never detected, there is no evidence
    # for a change in its frequency.
    if p0 == 0:
        return 1.0

    # Run DP on the observed data.
    observed_cps = find_change_point(tcr, c)

    S_obs = calculate_improvement(tcr, observed_cps)

    # Simulate data under the null hypothesis.
    simulated_statistics = []

    for _ in range(B):
        simulated_tcr = tcr.copy()

        simulated_counts = rng.binomial(
            n=depths.astype(int),
            p=p0
        )

        # Replace counts only at sequenced visits.
        simulated_tcr.loc[observed, "count"] = simulated_counts

        # Re-run the same DP procedure.
        simulated_cps = find_change_point(simulated_tcr, c)

        S_sim = calculate_improvement(
            simulated_tcr,
            simulated_cps
        )

        simulated_statistics.append(S_sim)

    # Empirical bootstrap p-value.
    p_value = (
        1 + np.sum(np.array(simulated_statistics) >= S_obs)
    ) / (B + 1)

    return p_value


def apply_bh_correction(results):
    """
    Apply Benjamini-Hochberg correction across clonotypes.

    results must contain:
        clonotype
        p_value
    """

    results = results.copy()

    valid = results["p_value"].notna()

    results["adjusted_p_value"] = np.nan
    results["significant"] = False

    if valid.any():
        reject, adjusted_p, _, _ = multipletests(
            results.loc[valid, "p_value"],
            alpha=0.05,
            method="fdr_bh"
        )

        results.loc[valid, "adjusted_p_value"] = adjusted_p
        results.loc[valid, "significant"] = reject

    return results
