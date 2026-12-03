"""Score expansion baselines, calibrate thresholds and compute detection metrics."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import groupby
from math import inf, isfinite, nextafter
from numbers import Integral

def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def detection_metrics(labels, calls):
    labels, calls = tuple(labels), tuple(calls)
    if len(labels) != len(calls):
        raise ValueError("Labels and predictions must align")
    tp = sum(bool(label) and bool(call) for label, call in zip(labels, calls))
    fp = sum(not label and bool(call) for label, call in zip(labels, calls))
    fn = sum(bool(label) for label in labels) - tp
    tn = len(labels) - tp - fp - fn
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, precision=ratio(tp, tp + fp),
                recall=ratio(tp, tp + fn), f1=ratio(2 * tp, 2 * tp + fp + fn),
                fpr=ratio(fp, fp + tn))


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





@lru_cache(maxsize=65536)
def raw_fisher(x, y, baseline, later):
    from scipy.stats import fisher_exact
    return float(fisher_exact([[x, baseline-x], [y, later-y]]).pvalue)


def pairwise_raw(record):
    """Yield eligible raw Fisher comparisons and the observed pair universe."""
    samples, totals = record["sample_counts"], record["sample_totals"]
    baseline = totals[0] // 2
    if baseline <= 0:
        raise ValueError("Rescaled baseline depth must be positive")
    for follow, depth in zip(samples[1:], totals[1:]):
        union = {c for sample in (samples[0], follow) for c, x in sample.items() if x}
        for clone in union:
            x, y = samples[0].get(clone, 0), follow.get(clone, 0)
            if y and x * depth <= y * baseline:
                yield clone, raw_fisher(x, y, baseline, depth), len(union)


def clonetrack_style(record):
    best = dict.fromkeys(record["labels"], 1.0)
    for clone, raw, _ in pairwise_raw(record):
        if clone in best:
            best[clone] = min(best[clone], raw)
    return best


def _fold_scores(repertoire):
    samples, totals = repertoire["sample_counts"], repertoire["sample_totals"]
    return {
        clone: fold_change([sample.get(clone, 0) for sample in samples], totals)[1]
        for clone in repertoire["labels"]
    }


METHODS = {
    "fold_change": (_fold_scores, True, lambda score: score >= 2),
    "clonetrack_style": (clonetrack_style, False, lambda score: score < 1),
}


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


def evaluate_baselines(tuning, held_out, target_fpr):
    """Evaluate on disjoint repertoires already normalized and ordered by time."""
    tuning, held_out = tuple(tuning), tuple(held_out)
    ids = [row["replicate_id"] for row in (*tuning, *held_out)]
    if not tuning or not held_out or len(set(ids)) != len(ids):
        raise ValueError("Expected nonempty cohorts with unique, disjoint replicate IDs")
    if any(not row["labels"] for row in (*tuning, *held_out)):
        raise ValueError("Every repertoire needs a clone evaluation universe")
    null = [row for row in tuning if not any(row["labels"].values())]
    if any("condition" in row for row in tuning):
        null = [row for row in null if row["condition"] in ("null_fixed", "null_ctms")]
    if not null:
        raise ValueError("Tuning cohort needs at least one entirely stable repertoire")
    pair_sizes = Counter(row.get("pair_id", row["replicate_id"]) for row in null)
    output = {}
    for name, (score_repertoire, higher, allowed) in METHODS.items():
        def aligned(row):
            scores = score_repertoire(row)
            return [scores[clone] for clone in row["labels"]]

        null_scores, weights = [], []
        calibration_rows = []
        for row in null:
            scores = aligned(row)
            calibration_rows.append((row, scores))
            null_scores.extend(scores)
            pair = row.get("pair_id", row["replicate_id"])
            weights.extend([1 / (len(scores) * pair_sizes[pair])] * len(scores))
        threshold, tuning_fpr = calibrate_threshold(
            null_scores, target=target_fpr, higher_is_positive=higher,
            eligible=map(allowed, null_scores), weights=weights
        )
        tie_probability = 1.0
        if threshold is not None:
            boundary = nextafter(threshold, -inf if higher else inf)
            total = sum(weights)
            tie_mass = sum(w for score, w in zip(null_scores, weights) if score == boundary) / total
            tie_probability = min(1.0, max(0.0, (target_fpr - tuning_fpr) / tie_mass))
            threshold = boundary
        def call(score, record, clone):
            if score == threshold and tie_probability < 1 and allowed(score):
                key = repr((name, record["replicate_id"], clone)).encode()
                return int.from_bytes(sha256(key).digest()[:8], "big") / 2**64 < tie_probability
            return predict(score, threshold, higher_is_positive=higher, eligible=allowed(score))

        actual_tuning = sum(
            sum(call(score, row, clone) for clone, score in zip(row["labels"], aligned_scores))
            / (len(aligned_scores) * pair_sizes[row.get("pair_id", row["replicate_id"])])
            for row, aligned_scores in calibration_rows
        ) / len(pair_sizes)
        results = []
        for row in held_out:
            labels = list(row["labels"].values())
            scores = aligned(row)
            calls = [call(score, row, clone) for clone, score in zip(row["labels"], scores)]
            results.append(dict(condition=row["condition"], **detection_metrics(labels, calls)))
        output[name] = dict(replicates=results, threshold=threshold,
                            tie_probability=tie_probability, tuning_fpr=actual_tuning)
    return output
