"""Sustained fold-change baseline for observed, chronologically ordered samples."""
from math import isfinite
from numbers import Integral


def fold_change(counts, sample_totals, *, pseudocount=0.5):
    """Return per-timepoint ratios and the strongest two-point sustained ratio.

    With zero baseline count, substitute pseudocount / baseline depth.
    A series without two post-baseline observations gets sustained score 0.
    """
    if len(counts) != len(sample_totals) or len(counts) == 0:
        raise ValueError("Expected paired, nonempty counts and sample totals")
    if not isfinite(pseudocount) or pseudocount <= 0:
        raise ValueError("Expected a positive finite pseudocount")
    for count, total in zip(counts, sample_totals):
        if not isinstance(count, Integral) or not isinstance(total, Integral) or total <= 0 or not 0 <= count <= total:
            raise ValueError("Expected integer counts with 0 <= count <= positive total")

    baseline = (int(counts[0]) or pseudocount) / int(sample_totals[0])
    ratios = (1.0, *(int(count) / int(total) / baseline
                     for count, total in zip(counts[1:], sample_totals[1:])))
    sustained = max((min(a, b) for a, b in zip(ratios[1:], ratios[2:])), default=0.0)
    return ratios, sustained
