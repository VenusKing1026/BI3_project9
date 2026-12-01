def get_penalty(segments, tcr, c):
    """
    Calculate the linear penalty for change-point detection.

    Penalty = c * T

    T: total number of planned time points
    c: calibrated penalty coefficient
    """

    T = len(tcr)

    if T <= 1:
        return 0.0

    n_segments = len(segments)

    # No penalty for the first segment.
    return max(0, n_segments - 1) * c * T
