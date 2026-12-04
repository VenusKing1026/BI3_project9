"""Plot the highest-ranked significant change points from run_pipeline."""

from math import nan


def plot_trajectory(results, *, output=None, alpha=0.05, top_n=5):
    """Plot each clone selected by the top-ranked CPs, showing all its CPs."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    if not 0 < alpha <= 1 or top_n < 1:
        raise ValueError("Expected 0 < alpha <= 1 and top_n >= 1")

    candidates = [
        (result, point)
        for result in results
        for point in result["change_points"]
        if point["p_value_bh"] <= alpha and point["log2_fold_change"] is not None
    ]
    candidates.sort(key=lambda entry: abs(entry[1]["log2_fold_change"]), reverse=True)
    selected = {}
    for result, _ in candidates[:top_n]:
        key = tuple(result[column] for column in ("subject_id", "cdr3_nt", "v_gene", "j_gene"))
        selected.setdefault(key, result)
    figure, axes = plt.subplots(
        max(1, len(selected)), figsize=(8, 2.8 * max(1, len(selected))),
        squeeze=False, layout="constrained",
    )
    if not selected:
        axes[0, 0].set_axis_off()
        axes[0, 0].text(0.5, 0.5, "No significant change points with defined log2 fold change",
                        ha="center", va="center")

    for ax, result in zip(axes[:, 0], selected.values()):
        series = result["trajectory"]
        visits = series["visit_order"].tolist()
        abundances = (series["count"] / series["sample_total"]).tolist()
        x, y = [], []
        for i, (visit, abundance) in enumerate(zip(visits, abundances)):
            if i and visit != visits[i - 1] + 1:
                x.append(nan)
                y.append(nan)
            x.append(visit)
            y.append(abundance)
        ax.plot(x, y, marker="o")
        for point in result["change_points"]:
            i = point["position"]
            ax.axvline((visits[i - 1] + visits[i]) / 2, color="red", linestyle="--")
        ax.set(
            title=f"{result['subject_id']} · {result['cdr3_nt']} · "
                  f"{result['v_gene']}/{result['j_gene']}",
            xlabel="Visit order", ylabel="Relative abundance",
        )
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))

    if output is not None:
        figure.savefig(output, dpi=180)
    return figure
