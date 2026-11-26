"""Independent exhaustive oracle for the binomial segmentation objective."""
from itertools import combinations
from math import fsum, isfinite, log, log1p
from numbers import Integral
from random import Random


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
