"""Measure one stage at a time with a warm-up call."""
from statistics import median, quantiles
from time import perf_counter
import tracemalloc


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
