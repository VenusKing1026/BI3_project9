"""Plot validation metrics from the benchmark result CSV."""
import argparse
import csv
from pathlib import Path


def plot_validation_csv(input_path, output_dir):
    """Plot detection metrics from the fixed operating points in a benchmark CSV."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    with input_path.open(encoding="utf-8-sig", newline="") as source:
        rows = {(row["method"], row["condition"]): row for row in csv.DictReader(source)}
    methods = ("dp_csv", "clonetrack_style", "fold_change")
    labels = ("DP (CSV)", "CloneTrack-style", "Fold change")
    colors = ("#087F77", "#3569A8", "#B56729")
    focus = [rows[method, "mixed_ctms"] for method in methods]
    target, = {float(row["target_fpr"]) for row in focus}
    null_fpr = []
    for method in methods:
        null = [rows[method, condition] for condition in ("null_fixed", "null_ctms")]
        false_positives = sum(int(row["fp"]) for row in null)
        true_negatives = sum(int(row["tn"]) for row in null)
        null_fpr.append(false_positives / (false_positives + true_negatives))

    output_dir.mkdir(parents=True, exist_ok=True)
    summary, axes = plt.subplots(1, 3, figsize=(11, 4), layout="constrained")
    for ax, title, values in zip(axes, ("Pure-null FPR", "Mixed CTMS recall", "Mixed CTMS precision"),
                                 (null_fpr, [float(row["recall"]) for row in focus],
                                  [float(row["precision"]) for row in focus])):
        bars = ax.bar(labels, values, color=colors)
        ax.bar_label(bars, labels=[f"{value:.2%}" for value in values], padding=4)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_ylim(0, max(values) * 1.26)
        ax.tick_params(axis="x", labelrotation=15)
        ax.set_title(title)
    axes[0].axhline(target, color="#333333", linestyle="--", label=f"Dev target {target:.4%}")
    axes[0].legend(loc="upper left", frameon=False, fontsize=8)
    summary_path = output_dir / "validation_summary.png"
    summary.savefig(summary_path, dpi=200)
    plt.close(summary)

    conditions = [condition for (method, condition), row in rows.items()
                  if method == methods[0] and row["recall"]]
    figure, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    for idx, (method, label, color) in enumerate(zip(methods, labels, colors)):
        ax.barh([pos + (idx - 1) * .24 for pos in range(len(conditions))],
                [float(rows[method, condition]["recall"]) for condition in conditions],
                height=.23, label=label, color=color)
    ax.set_yticks(range(len(conditions)), conditions)
    ax.invert_yaxis()
    ax.set(xlim=(0, 1), xlabel="Sustained-expansion recall", title="Validation recall by scenario")
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc="lower right", frameon=False)
    scenario_path = output_dir / "validation_recall_by_scenario.png"
    figure.savefig(scenario_path, dpi=200)
    plt.close(figure)
    return summary_path, scenario_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot an existing CSV benchmark result.")
    parser.add_argument("results_csv", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    for path in plot_validation_csv(args.results_csv, args.output_dir or args.results_csv.parent):
        print(path)
