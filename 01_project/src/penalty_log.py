import math


def get_penalty(segments, tcr, c):
    """
    Calculate the penalty for introducing segments.

    Penalty = c * log(T)

    T: total number of planned time points
    c: calibrated penalty coefficient
    """

    T = len(tcr)

    if T <= 1:
        return 0.0

    # One penalty for each additional segment.
    n_segments = len(segments)

    return max(0, n_segments - 1) * c * math.log(T)
