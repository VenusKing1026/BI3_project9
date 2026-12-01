"""Score threshold calibration on independent null simulations."""
from itertools import groupby
from math import inf, isfinite, nextafter


def calibrate_threshold(null_scores, *, target=0.05, higher_is_positive=True,
                        eligible=None, weights=None):
    """Return (inclusive threshold, calibration FPR); None means no score cutoff.

    Choose the most permissive threshold at or below target. Tied scores
    enter together. Ineligible clones still contribute to the denominator.
    Supply per-clone weights of 1 / subject size for subject-weighted FPR.
    """
    scores = list(null_scores)
    flags = [True] * len(scores) if eligible is None else list(eligible)
    mass = [1.0] * len(scores) if weights is None else list(weights)
    if not scores or not len(scores) == len(flags) == len(mass) or not 0 <= target < 1:
        raise ValueError("Expected aligned null scores and 0 <= target < 1")
    if any(not isfinite(score) for score in scores) or any(not isfinite(w) or w <= 0 for w in mass):
        raise ValueError("Scores must be finite and weights finite and positive")
    total = sum(mass)
    selected = sorted(((s, w) for s, w, ok in zip(scores, mass, flags) if ok),
                      key=lambda row: row[0], reverse=higher_is_positive)
    cumulative = 0.0
    threshold = None
    for score, ties in groupby(selected, key=lambda row: row[0]):
        updated = cumulative + sum(weight for _, weight in ties)
        if updated / total > target + 1e-12:
            threshold = nextafter(score, inf if higher_is_positive else -inf)
            break
        cumulative = updated
    return threshold, cumulative / total


def predict(score, threshold, *, higher_is_positive=True, eligible=True):
    if not eligible:
        return False
    if threshold is None:
        return True
    return score >= threshold if higher_is_positive else score <= threshold
