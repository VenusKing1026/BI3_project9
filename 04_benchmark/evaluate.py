"""Detection metrics, change-point matching and replicate-level uncertainty."""
from functools import lru_cache
from itertools import groupby
from math import isfinite
from random import Random
from statistics import median, quantiles


def _ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def detection_metrics(labels, calls):
    labels, calls = tuple(labels), tuple(calls)
    if len(labels) != len(calls):
        raise ValueError("Labels and predictions must align")
    tp = sum(bool(label) and bool(call) for label, call in zip(labels, calls))
    fp = sum(not label and bool(call) for label, call in zip(labels, calls))
    fn = sum(bool(label) for label in labels) - tp
    tn = len(labels) - tp - fp - fn
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, precision=_ratio(tp, tp + fp),
                recall=_ratio(tp, tp + fn), f1=_ratio(2 * tp, 2 * tp + fp + fn),
                fpr=_ratio(fp, fp + tn))


def precision_recall(labels, scores, *, higher_is_positive=True):
    """Return tied-score PR points and step-interpolated PR area (average precision)."""
    labels, scores = tuple(labels), tuple(scores)
    if len(labels) != len(scores) or any(not isfinite(score) for score in scores):
        raise ValueError("Expected aligned labels and finite scores")
    positives = sum(map(bool, labels))
    if not positives:
        return [], None
    ranked = sorted(zip(scores, labels), key=lambda row: row[0], reverse=higher_is_positive)
    points = []
    tp = called = 0
    area = last_recall = 0.0
    for score, ties in groupby(ranked, key=lambda row: row[0]):
        for _, label in ties:
            called += 1
            tp += bool(label)
        recall, precision = tp / positives, tp / called
        area += (recall - last_recall) * precision
        points.append(dict(threshold=score, recall=recall, precision=precision))
        last_recall = recall
    return points, area


def match_change_points(truth, predicted, *, tolerance=1):
    """Match observed-sample indices one-to-one, maximizing matches then minimizing error."""
    truth, predicted = tuple(sorted(set(truth))), tuple(sorted(set(predicted)))
    if tolerance < 0:
        raise ValueError("Tolerance must be nonnegative")

    @lru_cache(maxsize=None)
    def best(i, j):
        if i == len(truth) or j == len(predicted):
            return ()
        options = [best(i + 1, j), best(i, j + 1)]
        if abs(truth[i] - predicted[j]) <= tolerance:
            options.append(((truth[i], predicted[j]), *best(i + 1, j + 1)))
        return min(options, key=lambda pairs: (-len(pairs), sum(abs(a - b) for a, b in pairs), pairs))

    pairs = best(0, 0)
    errors = [abs(a - b) for a, b in pairs]
    matched = len(pairs)
    return dict(pairs=pairs, tp=matched, fp=len(predicted) - matched,
                fn=len(truth) - matched, precision=_ratio(matched, len(predicted)),
                recall=_ratio(matched, len(truth)), errors=errors,
                median_error=median(errors) if errors else None)


def summarize_replicates(values, *, bootstrap_draws=2000, seed=0):
    """Summarize defined replicates and bootstrap the median across replicates."""
    values = tuple(values)
    finite = [value for value in values if value is not None]
    if bootstrap_draws < 2 or any(not isfinite(value) for value in finite):
        raise ValueError("Expected finite replicate values and at least two draws")
    if not finite:
        return dict(n=0, n_undefined=len(values), median=None, q1=None, q3=None, ci95=None)
    if len(finite) == 1:
        return dict(n=1, n_undefined=len(values) - 1, median=finite[0],
                    q1=finite[0], q3=finite[0], ci95=None)
    q1, _, q3 = quantiles(finite, n=4, method="inclusive")
    random = Random(seed)
    samples = [median(random.choices(finite, k=len(finite))) for _ in range(bootstrap_draws)]
    percentiles = quantiles(samples, n=40, method="inclusive")
    return dict(n=len(finite), n_undefined=len(values) - len(finite),
                median=median(finite), q1=q1, q3=q3,
                ci95=(percentiles[0], percentiles[-1]))
