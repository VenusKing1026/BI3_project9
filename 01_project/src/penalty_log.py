import math


def get_penalty(segments, tcr, c):
    """
    Calculate the logarithmic penalty for change-point detection.

    Penalty = (m - 1) * c * log(T)

    Parameters
    ----------
    segments : list
        Current segmentation.
    tcr : pandas.DataFrame
        Clonotype time-series data containing sampled visits only.
    c : float
        Calibrated penalty coefficient.

    Returns
    -------
    float
        Total penalty for introducing additional segments.
    """

    T = len(tcr)
    m = len(segments)

    if T <= 1 or m <= 1:
        return 0.0

    return (m - 1) * c * math.log(T)
