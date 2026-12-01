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
    return pooled_binomial_cost(K, N)


def pooled_binomial_cost(count, total):
    """Return the binomial cost at the pooled maximum-likelihood frequency."""
    if count == 0 or count == total:
        return 0.0

    frequency = count / total
    return -(count * math.log(frequency) + (total - count) * math.log(1 - frequency))
