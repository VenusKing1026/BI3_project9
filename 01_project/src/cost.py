import math
import pandas as pd


def segment_cost(tcr: pd.DataFrame, start: int, end: int) -> float:
    """
    Calculate the pooled binomial negative log-likelihood
    for one clonotype over the interval [start, end).

    Required columns:
        count: clonotype count at each planned visit
        sample_total: sequencing depth at each planned visit

    0   = sequenced, but clonotype not detected
    NA  = no sequencing performed
    """

    segment = tcr.iloc[start:end].copy()

    # Keep only visits where sequencing was performed.
    observed = segment[segment["sample_total"].notna()]

    # No sequencing observations in this segment.
    if observed.empty:
        return float("inf")

    # A sequenced visit should have a valid count.
    if observed["count"].isna().any():
        raise ValueError(
            "Missing count in a sequenced visit. "
            "Please check the input data."
        )

    counts = observed["count"].astype(float)
    depths = observed["sample_total"].astype(float)

    if (counts < 0).any() or (depths <= 0).any():
        raise ValueError("Counts must be non-negative and depths must be positive.")

    if (counts > depths).any():
        raise ValueError("Clonotype count cannot exceed sequencing depth.")

    K = counts.sum()
    N = depths.sum()

    theta = K / N

    # Handle boundary cases to avoid log(0).
    if theta == 0 or theta == 1:
        return 0.0

    cost = -(
        K * math.log(theta)
        + (N - K) * math.log(1 - theta)
    )

    return cost
