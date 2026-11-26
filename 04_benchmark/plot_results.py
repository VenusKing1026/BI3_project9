"""Render benchmark figures from result rows using Matplotlib."""
from collections import defaultdict
from pathlib import Path


def plot_results(detection_rows, localization_rows, timing_rows, output_dir):
    """Write figures for whichever of the three inputs contain result rows."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    paths = []
    for rows, filename, x_key, y_key, xlabel, ylabel in (
        (detection_rows, "recall_fpr.png", "fpr", "recall", "Held-out clone-level FPR", "Recall"),
        (timing_rows, "runtime.png", "clones", "median_seconds", "Number of clones", "Median seconds"),
    ):
        groups = defaultdict(list)
        for row in rows:
            if row[x_key] is not None and row[y_key] is not None:
                groups[row["series"]].append(row)
        if not groups:
            continue
        fig, ax = plt.subplots(layout="constrained")
        for label, group in sorted(groups.items()):
            group.sort(key=lambda row: row[x_key])
            (line,) = ax.plot([row[x_key] for row in group], [row[y_key] for row in group],
                             marker="o", label=label)
            if x_key == "clones":
                for row in group:
                    if row.get("q1_seconds") is not None and row.get("q3_seconds") is not None:
                        ax.vlines(row[x_key], row["q1_seconds"], row["q3_seconds"],
                                  color=line.get_color())
        if x_key == "fpr":
            ax.axvline(0.05, color="0.5", linestyle="--", linewidth=1)
        else:
            ax.set_xscale("log")
        ax.set(xlabel=xlabel, ylabel=ylabel)
        ax.legend()
        path = output / filename
        fig.savefig(path, dpi=180)
        plt.close(fig)
        paths.append(path)

    localization = tuple(localization_rows)
    if localization:
        fig, (error_ax, recall_ax) = plt.subplots(2, 1, layout="constrained")
        positions = range(1, len(localization) + 1)
        for position, row in zip(positions, localization):
            if row["errors"]:
                error_ax.boxplot(row["errors"], positions=[position])
            if row["recall"] is not None:
                recall_ax.bar(position, row["recall"])
        for ax in (error_ax, recall_ax):
            ax.set_xticks(list(positions), [row["series"] for row in localization],
                          rotation=20, ha="right")
        error_ax.set_ylabel("Absolute error (sampling intervals)")
        recall_ax.set(ylabel="Within-tolerance recall", ylim=(0, 1))
        path = output / "change_points.png"
        fig.savefig(path, dpi=180)
        plt.close(fig)
        paths.append(path)
    return paths
