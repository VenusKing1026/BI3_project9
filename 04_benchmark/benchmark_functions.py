"""Score expansion baselines, calibrate thresholds and compute detection metrics."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate, combinations, groupby
from math import fsum, inf, isfinite, log, log1p, nextafter
from numbers import Integral
from random import Random
from statistics import median, quantiles
from time import perf_counter
import tracemalloc

def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def adjacent_scores(record, clone):
    """Yield visit and symmetric adjacent FC with Jeffreys-smoothed frequencies."""
    previous = None
    previous_count = None
    for visit, sample, depth in zip(record["observed_visits"], record["sample_counts"], record["sample_totals"]):
        count = sample.get(clone, 0)
        frequency = (count + 0.5) / (depth + 1)
        if previous is not None:
            score = max(frequency / previous, previous / frequency)
            yield visit, 1.0 if count == previous_count == 0 else score
        previous, previous_count = frequency, count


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


@lru_cache(maxsize=65536)
def raw_fisher(x, y, baseline, later):
    from scipy.stats import fisher_exact
    return float(fisher_exact([[x, baseline-x], [y, later-y]]).pvalue)


def pairwise_raw(record):
    """Yield eligible raw Fisher comparisons and the right-hand visit."""
    samples, totals = record["sample_counts"], record["sample_totals"]
    baseline = totals[0] // 2
    if baseline <= 0:
        raise ValueError("Rescaled baseline depth must be positive")
    for visit, follow, depth in zip(record["observed_visits"][1:], samples[1:], totals[1:]):
        union = {c for sample in (samples[0], follow) for c, x in sample.items() if x}
        for clone in union:
            x, y = samples[0].get(clone, 0), follow.get(clone, 0)
            if y and x * depth <= y * baseline:
                yield clone, raw_fisher(x, y, baseline, depth), visit


def clonetrack_style(record):
    best = dict.fromkeys(record["labels"], 1.0)
    for clone, raw, _ in pairwise_raw(record):
        if clone in best:
            best[clone] = min(best[clone], raw)
    return best


def _fold_scores(repertoire):
    return {clone: max((score for _, score in adjacent_scores(repertoire, clone)), default=1.0)
            for clone in repertoire["labels"]}


METHODS = {
    "adjacent_fc": (_fold_scores, True, lambda score: score > 1),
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
            first_visit = {}
            positives = {clone for clone, flag in zip(row["labels"], calls) if flag and row["labels"][clone]}
            if name == "adjacent_fc":
                for clone in positives:
                    first_visit[clone] = next(visit for visit, score in adjacent_scores(row, clone)
                                              if predict(score, threshold, eligible=allowed(score)))
            elif positives:
                for clone, score, visit in pairwise_raw(row):
                    if clone in positives and predict(score, threshold, higher_is_positive=False,
                                                      eligible=allowed(score)):
                        first_visit.setdefault(clone, visit)
            results.append(dict(condition=row["condition"], subject=row["replicate_id"],
                                first_visit=first_visit, **detection_metrics(labels, calls)))
        output[name] = dict(replicates=results, threshold=threshold,
                            tie_probability=tie_probability, tuning_fpr=actual_tuning)
    return output


def optimal_partitions(counts, sample_totals, penalty, *, min_length=1, atol=1e-10):
    """Return (best objective, optimal boundaries), using zero-based segment starts."""
    size = len(counts)
    if len(sample_totals) != size or not 1 <= size <= 12:
        raise ValueError("Expected 1 to 12 paired observations")
    if not isinstance(min_length, Integral) or not 1 <= min_length <= size:
        raise ValueError("Invalid minimum segment length")
    if not isfinite(penalty) or penalty < 0 or not isfinite(atol) or atol < 0:
        raise ValueError("Penalty and tolerance must be finite and nonnegative")
    for count, total in zip(counts, sample_totals):
        if not isinstance(count, Integral) or not isinstance(total, Integral) or not 0 <= count <= total or total <= 0:
            raise ValueError("Expected integer counts with 0 <= count <= positive total")
    counts = tuple(map(int, counts))
    sample_totals = tuple(map(int, sample_totals))
    scores = {}
    for start in range(size):
        for stop in range(start + min_length, size + 1):
            successes = sum(counts[start:stop])
            depth = sum(sample_totals[start:stop])
            if successes in (0, depth):
                scores[start, stop] = 0.0
            elif successes <= depth // 2:
                frequency = successes / depth
                scores[start, stop] = successes * log(frequency) + (depth - successes) * log1p(-frequency)
            else:
                failures = depth - successes
                frequency = failures / depth
                scores[start, stop] = successes * log1p(-frequency) + failures * log(frequency)

    objectives = []
    for changes in range(size // min_length):
        for cuts in combinations(range(1, size), changes):
            edges = (0, *cuts, size)
            segments = tuple(zip(edges, edges[1:]))
            if all(segment in scores for segment in segments):
                objective = fsum(scores[segment] for segment in segments) - changes * penalty
                objectives.append((cuts, objective))

    best = max(objective for _, objective in objectives)
    return best, tuple(cuts for cuts, objective in objectives if best - objective <= atol)


def check_dp(counts, sample_totals, penalty, boundaries, objective, *, min_length=1, atol=1e-10):
    """Check one DP result after converting its boundaries to segment starts."""
    best, partitions = optimal_partitions(
        counts, sample_totals, penalty, min_length=min_length, atol=atol
    )
    return abs(objective - best) <= atol and tuple(boundaries) in partitions


def verify_dp(fit_dp, *, random_cases=50, seed=0, min_length=1, atol=1e-10):
    """Compare a DP callback returning (objective, boundaries) with the oracle."""
    if not isinstance(min_length, Integral) or not 1 <= min_length <= 12:
        raise ValueError("Expected a minimum length between 1 and 12")
    if not isinstance(random_cases, Integral) or random_cases < 0:
        raise ValueError("Expected a nonnegative integer number of random cases")
    cases = [
        ("zero", (0, 0, 0), (9, 10, 12), 0),
        ("all_successes", (9, 10, 12), (9, 10, 12), 1),
        ("constant_frequency", (1, 3, 2, 4), (10, 30, 20, 40), 1),
        ("sustained_step", (1, 1, 10, 10), (20, 20, 20, 20), 2),
        ("multiple_steps", (1, 1, 10, 10, 1, 1), (20,) * 6, 2),
        ("missing_interior_sample", (1, 2, 8, 9), (10, 20, 10, 10), 2),
    ]
    random = Random(seed)
    for index in range(random_cases):
        totals = tuple(random.randint(1, 100) for _ in range(random.randint(min_length, 12)))
        counts = tuple(random.randint(0, depth) for depth in totals)
        cases.append((f"random_{index}", counts, totals, random.choice((0, 0.5, 2, 10))))

    rows = []
    for name, counts, totals, penalty in cases:
        if len(counts) < min_length:
            continue
        best, optimal = optimal_partitions(counts, totals, penalty, min_length=min_length, atol=atol)
        objective, boundaries = fit_dp(counts, totals, penalty, min_length=min_length)
        boundaries = tuple(boundaries)
        rows.append(dict(case=name, counts=counts, sample_totals=totals, penalty=penalty,
                         oracle_objective=best, dp_objective=objective,
                         dp_boundaries=boundaries, objective_agrees=abs(objective - best) <= atol,
                         boundaries_optimal=boundaries in optimal))
    return rows


def time_stage(operation, *, repeats=30, measure_memory=False):
    """Return seconds and optional peak traced Python bytes for a fresh call."""
    if repeats < 2:
        raise ValueError("At least two timed repetitions are required")
    operation()
    samples = []
    for _ in range(repeats):
        start = perf_counter()
        operation()
        samples.append(perf_counter() - start)
    q1, _, q3 = quantiles(samples, n=4, method="inclusive")
    peak = None
    if measure_memory:
        if tracemalloc.is_tracing():
            raise RuntimeError("Memory tracing is already active")
        tracemalloc.start()
        try:
            operation()
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
    return dict(repeats=repeats, median_seconds=median(samples), q1_seconds=q1,
                q3_seconds=q3, peak_python_bytes=peak)

def dp_fit(find_change_point, counts, totals, penalty, *, min_length=1):
    """Run the supplied DP recurrence with pooled binomial segment costs."""
    if min_length != 1:
        raise ValueError("The team DP uses a minimum segment length of one")
    count_prefix = list(accumulate(counts, initial=0))
    depth_prefix = list(accumulate(totals, initial=0))

    def cost(_, start, end):
        count = count_prefix[end] - count_prefix[start]
        depth = depth_prefix[end] - depth_prefix[start]
        if count in (0, depth):
            return 0.0
        frequency = count / depth
        return -(count * log(frequency) + (depth - count) * log1p(-frequency))

    cuts = find_change_point(counts, cost, penalty=penalty)
    edges = [0, *cuts, len(counts)]
    objective = -fsum(cost(counts, left, right) for left, right in zip(edges, edges[1:]))
    return objective - penalty * len(cuts), cuts
