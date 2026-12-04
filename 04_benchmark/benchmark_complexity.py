"""Measure algorithm runtime and peak Python allocations on simulated trajectories."""

import csv
from itertools import islice
from math import isclose
from pathlib import Path
from random import Random
from statistics import median
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
import tracemalloc
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "01_project" / "src"))
from adaptor import iter_clonotype_series
from DP import DynamicProgramme
from pipeline import fit_clonotype


def fold_change(counts, totals):
    """Score a sustained increase across two adjacent post-baseline visits."""
    baseline = (counts[0] or 0.5) / totals[0]
    ratios = [count / total / baseline for count, total in zip(counts[1:], totals[1:])]
    return max((min(a, b) for a, b in zip(ratios, ratios[1:])), default=0.0)


def load_trajectories():
    data_dir = ROOT / "01_project" / "data"
    archive = data_dir / "simulated_data.zip"
    prefix = Path("simulated data") / "train"
    if not archive.is_file():
        archive = data_dir / "example" / "train.zip"
        prefix = Path("train")
    with TemporaryDirectory() as temp, ZipFile(archive) as data:
        data.extractall(temp, members=[(prefix / name).as_posix()
                                       for name in ("samples.tsv", "clonotype_counts.tsv")])
        reader = iter_clonotype_series(Path(temp) / prefix)
        try:
            pool = [
                (series["count"].tolist(), series["sample_total"].tolist())
                for _, series in islice(reader, 5000) if len(series) == 9
            ]
        finally:
            reader.close()
    return Random(0).sample(pool, 500)


def measure(algorithm, trajectories):
    def run():
        for counts, totals in trajectories:
            algorithm(counts, totals)

    elapsed = []
    for _ in range(5):
        start = perf_counter()
        run()
        elapsed.append(perf_counter() - start)
    # Use a separate pass so tracemalloc does not slow the timed runs.
    tracemalloc.start()
    try:
        run()
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return median(elapsed), peak


def plot(rows, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    charts = (
        ("seconds", 1000, "Median runtime (ms)", "algorithm_runtime.png", "log"),
        ("peak_bytes", 1 / 1024, "Peak Python allocation (KiB)", "algorithm_memory.png", "linear"),
    )
    for metric, scale, y_label, filename, axis_scale in charts:
        fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
        for name in ("Fold change", "Brute force", "DP"):
            samples = sorted(
                (row for row in rows if row["sweep"] == "clones" and row["algorithm"] == name),
                key=lambda row: int(row["clones"]),
            )
            ax.plot([int(row["clones"]) for row in samples],
                    [float(row[metric]) * scale for row in samples], "o-", label=name)
        ax.set(xlabel="Clonotypes (9 visits each)", ylabel=y_label, yscale=axis_scale,
               xticks=[10, 50, 100, 250, 500])
        ax.grid(alpha=0.2)
        ax.legend()
        fig.savefig(output / filename, dpi=180)
        plt.close(fig)


def main():
    trajectories = load_trajectories()
    penalty = 9
    brute_force = DynamicProgramme.brute_force
    algorithms = {
        "Fold change": fold_change,
        "Brute force": lambda counts, totals: brute_force(counts, totals, penalty),
        "DP": lambda counts, totals: fit_clonotype(counts, totals, penalty),
    }
    for counts, totals in trajectories[:100]:
        _, optimum = brute_force(counts, totals, penalty)
        cuts, cost = fit_clonotype(counts, totals, penalty)
        edges = (0, *cuts, len(counts))
        score = sum(cost(a, b) for a, b in zip(edges, edges[1:])) + len(cuts) * penalty
        if not isclose(score, optimum, rel_tol=1e-12, abs_tol=1e-12):
            raise AssertionError("DP and brute force disagree on the optimum")

    designs = [("clones", n, 9) for n in (10, 50, 100, 250, 500)]
    designs += [("visits", 100, n) for n in range(3, 10)]
    rows = []
    for sweep, clones, visits in designs:
        batch = [(counts[:visits], totals[:visits]) for counts, totals in trajectories[:clones]]
        for name, algorithm in algorithms.items():
            seconds, peak = measure(algorithm, batch)
            rows.append(dict(sweep=sweep, algorithm=name, clones=clones, visits=visits,
                             seconds=seconds, peak_bytes=peak))

    output = ROOT / "04_benchmark" / "results" / "complexity.csv"
    with output.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, ROOT / "03_figures")


if __name__ == "__main__":
    main()
