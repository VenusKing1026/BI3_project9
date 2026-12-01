import math
import pandas as pd


def segment_cost(tcr: pd.DataFrame, start: int, end: int) -> float:
    """
    Calculate the pooled binomial negative log-likelihood
    for one clonotype over the interval [start, end).

    Required columns:
        count: clonotype count at each sampled visit
        sample_total: sequencing depth at each sampled visit

    Data preprocessing is handled by the adapter:
        - Unsequenced visits (NA) are excluded.
        - Undetected clonotypes are represented as count = 0.
    """

    # Select the segment [start, end).
    segment = tcr.iloc[start:end]

    if segment.empty:
        raise ValueError("The segment must contain at least one observation.")

    counts = segment["count"].astype(float)
    depths = segment["sample_total"].astype(float)

    # Validate input data.
    if counts.isna().any() or depths.isna().any():
        raise ValueError("Missing values found. Check the adapter output.")

    if (counts < 0).any() or (depths <= 0).any():
        raise ValueError(
            "Counts must be non-negative and sequencing depths must be positive."
        )

    if (counts > depths).any():
        raise ValueError("Clonotype count cannot exceed sequencing depth.")

    # Calculate pooled count and total sequencing depth.
    K = counts.sum()
    N = depths.sum()

    # Maximum likelihood estimate of the binomial probability.
    theta = K / N

    # Boundary cases: theta = 0 or theta = 1.
    if theta == 0 or theta == 1:
        return 0.0

    # Pooled binomial negative log-likelihood.
    cost = -(
        K * math.log(theta)
        + (N - K) * math.log(1 - theta)
    )

    return cost
