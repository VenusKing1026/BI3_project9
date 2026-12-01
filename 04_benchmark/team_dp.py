"""Team DP adapted from BI3_project9/01_project/src at 43d3ea88.

Use prefix counts and evaluate the same pooled binomial objective for all clones.
One c*log(planned visits) penalty is charged per new boundary.
"""
import numpy as np
from scipy.special import xlogy


def fit(counts, depths, penalty):
    counts = np.asarray(counts)
    depths = np.asarray(depths)
    if (counts.ndim != 2 or depths.shape != (counts.shape[1],) or
            not depths.size or np.any(depths <= 0) or np.any(counts < 0)
            or np.any(counts > depths) or penalty < 0):
        raise ValueError("Invalid count matrix, depths or penalty")
    prefix = np.pad(counts.cumsum(axis=1), ((0, 0), (1, 0)))
    total = np.r_[0, depths.cumsum()]
    best = np.zeros(prefix.shape)
    previous = np.zeros(prefix.shape, dtype=int)
    best[:, 0] = penalty
    for end in range(1, total.size):
        k = prefix[:, end, None] - prefix[:, :end]
        n = total[end] - total[:end]
        segment = xlogy(k, k/n) + xlogy(n-k, (n-k)/n)
        candidate = best[:, :end] + segment - penalty
        previous[:, end] = candidate.argmax(axis=1)
        best[:, end] = candidate.max(axis=1)
    return best[:, -1], best[:, -1] - segment[:, 0], previous


def boundaries(previous):
    cuts = []
    start = previous[-1]
    while start:
        cuts.append(int(start))
        start = previous[start]
    return cuts[::-1]


def dp_scores(record):
    clones = tuple(record["labels"])
    counts = [[sample.get(clone, 0) for sample in record["sample_counts"]] for clone in clones]
    planned = record.get("planned_visits", len(record["sample_totals"]))
    _, gains, prev = fit(counts, record["sample_totals"], np.log(planned))
    return dict(zip(clones, np.where(prev[:, -1] > 0, gains, 0.0).tolist()))
