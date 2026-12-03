"""Plot DP sensitivity and optional validation method comparisons."""

import argparse
import csv
from pathlib import Path

from PIL import Image, ImageColor, ImageDraw, ImageFont

C_VALUES = (0.1, 1.0, 10.0)
SERIES = (
    ("linear", "fisher", "#28649D", "Linear + Fisher"),
    ("linear", "bootstrap_b1000", "#28649D", "Linear + Bootstrap"),
    ("log", "fisher", "#B4501B", "Log + Fisher"),
    ("log", "bootstrap_b1000", "#B4501B", "Log + Bootstrap"),
)
PANELS = (
    ("Pure-null FPR (%)", "dev_fpr", 0.3),
    ("Recall (%)", "recall", 10),
    ("Precision (%)", "precision", 5),
    ("F1-score (%)", "f1", 5),
)


def load_candidates(path):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            key = (row["penalty_mode"], row["test"], float(row["c"]))
            if key[2] not in C_VALUES:
                continue
            if key in rows:
                raise ValueError(f"Duplicate configuration: {key}")
            rows[key] = row

    expected = {(mode, test, c) for mode, test, _, _ in SERIES for c in C_VALUES}
    if rows.keys() != expected:
        raise ValueError(f"Expected 12 configurations. Missing: {expected - rows.keys()}. "
                         f"Unexpected: {rows.keys() - expected}.")
    return rows


def plot_sensitivity(input_path, output_dir):
    rows = load_candidates(input_path)
    alpha, = {float(row["bh_alpha"]) for row in rows.values()}
    scale = 2
    ink = "#182536"
    image = Image.new("RGB", (1400 * scale, 990 * scale), "white")
    draw = ImageDraw.Draw(image)

    def point(x, y):
        return (round(x * scale), round(y * scale))

    def label(x, y, value, size, font="arial.ttf", anchor="mm", color=ink):
        try:
            face = ImageFont.truetype(font, size * scale)
        except OSError:
            face = ImageFont.load_default(size=size * scale)
        draw.text(point(x, y), value, font=face, fill=color, anchor=anchor)

    def line(start, end, color, width=1, dashed=False):
        if dashed:
            dx, dy = end[0] - start[0], end[1] - start[1]
            length = (dx ** 2 + dy ** 2) ** 0.5
            for offset in range(0, int(length), 18):
                distances = (offset, min(offset + 10, length))
                segment = [point(start[0] + dx * distance / length,
                                 start[1] + dy * distance / length)
                           for distance in distances]
                draw.line(segment, fill=color, width=width * scale)
        else:
            draw.line((point(*start), point(*end)), fill=color, width=width * scale)

    def marker(x, y, color, bootstrap):
        radius = 9 if bootstrap else 5
        bounds = (*point(x - radius, y - radius), *point(x + radius, y + radius))
        if bootstrap:
            draw.rectangle(bounds, outline=color, width=2 * scale)
        else:
            draw.ellipse(bounds, fill=color)

    label(700, 45, "DP sensitivity across 12 parameter configurations", 37, "arialbd.ttf")
    label(700, 88, f"Development set  |  BH-adjusted p <= {alpha:g}", 21, color="#46566B")
    for x, (_, test, color, name) in zip((181, 445, 727, 978), SERIES):
        bootstrap = test == "bootstrap_b1000"
        line((x, 137), (x + 53, 137), color, 3, bootstrap)
        marker(x + 26, 137, color, bootstrap)
        label(x + 65, 137, name, 23, anchor="lm")

    for index, (title, metric, step) in enumerate(PANELS):
        left = 118 + (index % 2) * 686
        top = 230 + (index // 2) * 374
        right, bottom = left + 525, top + 250
        max_percent = max(100 * float(row[metric]) for row in rows.values())
        tick_count = max(4, min(5, int(max_percent / step) + 1))
        if max_percent >= step * tick_count:
            step = max_percent / (tick_count - 1)
        upper = step * tick_count

        label(left - 72, top - 34, "ABCD"[index], 30, "arialbd.ttf")
        label((left + right) / 2, top - 34, title, 28)
        for tick in range(tick_count + 1):
            y = bottom - 250 * tick / tick_count
            line((left, y), (right, y), "#DFE5EC")
            tick_text = f"{tick * step:.1f}" if metric == "dev_fpr" else f"{tick * step:.3g}"
            label(left - 14, y, tick_text, 21, anchor="rm")
        line((left, top), (left, bottom), ink, 2)
        line((left, bottom), (right, bottom), ink, 2)

        x_positions = (left + 35, (left + right) / 2, right - 35)
        for x, c in zip(x_positions, C_VALUES):
            label(x, bottom + 25, f"{c:g}", 22)
        label((left + right) / 2, bottom + 53, "c", 23, "ariali.ttf")

        curves = []
        for mode, test, color, _ in SERIES:
            bootstrap = test == "bootstrap_b1000"
            values = [100 * float(rows[mode, test, c][metric]) for c in C_VALUES]
            points = list(zip(x_positions, [bottom - 250 * value / upper for value in values]))
            for start, end in zip(points, points[1:]):
                line(start, end, color, 3, bootstrap)
            curves.append((points, color, bootstrap))
        for points, color, bootstrap in sorted(curves, key=lambda curve: curve[2]):
            for x, y in points:
                marker(x, y, color, bootstrap)

    label(700, 953, "FPR pools null_fixed and null_ctms. Recall, precision and F1 use mixed_ctms.",
          20, color="#46566B")
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / "dp_sensitivity_12_configs.png"
    image.save(output_path, dpi=(300, 300))
    return output_path


METHODS = (
    ("dp_csv", "DP", "Linear + Fisher, c = 1", "#28649D"),
    ("clonetrack_style", "CloneTrack-style", "FPR calibrated", "#52677E"),
    ("adjacent_fc_fixed", "Adjacent FC", "Fixed 2-fold", "#B4501B"),
    ("adjacent_fc", "Adjacent FC", "FPR calibrated", "#24744F"),
)


def plot_validation(input_path, output_dir):
    with input_path.open(encoding="utf-8-sig", newline="") as source:
        rows = {(r["method"], r["condition"]): r for r in csv.DictReader(source)
                if r["split"] == "validation"}

    null_counts = []
    mixed = []
    for method, *_ in METHODS:
        null = [rows[method, scenario] for scenario in ("null_fixed", "null_ctms")]
        fp = sum(int(row["fp"]) for row in null)
        tn = sum(int(row["tn"]) for row in null)
        null_counts.append((fp, fp + tn))
        mixed.append(rows[method, "mixed_ctms"])

    panels = [
        ("Pure-null false-positive rate (%)", [100 * fp / n for fp, n in null_counts],
         [f"{100 * fp / n:.5g}%  ({fp:,}/{n:,})" for fp, n in null_counts], 25),
    ]
    for title, metric, step in (("Recall (%)", "recall", 25),
                                ("Precision and F1 (%)", "precision", 10),
                                 ):
        values = [100 * float(row[metric]) for row in mixed]
        panels.append((title, values, [f"{v:.2f}%" if v else "0%" for v in values], step))

    f1 = [100 * float(row["f1"]) for row in mixed]
    errors = [float(row["localization_mae_visits"]) if int(row["localization_n"]) else None
              for row in mixed]
    panels.append(("Change-point localization MAE (visits)", errors,
                   ["N/A" if e is None else f"{e:.2f}" for e in errors], 1))

    scale = 2
    image = Image.new("RGB", (1520 * scale, 1060 * scale), "white")
    draw = ImageDraw.Draw(image)
    ink = "#182536"

    def point(x, y):
        return (round(x * scale), round(y * scale))

    def text(x, y, value, size, bold=False, anchor="mm", color=ink):
        try:
            font = ImageFont.truetype("arialbd.ttf" if bold else "arial.ttf", size * scale)
        except OSError:
            font = ImageFont.load_default(size=size * scale)
        draw.text(point(x, y), value, fill=color, font=font, anchor=anchor)

    def line(x, y, end_x, end_y, color, width=1):
        draw.line((point(x, y), point(end_x, end_y)), fill=color, width=width * scale)

    text(760, 52, "Sustained expansion detection on the validation set", 40, True)
    text(760, 103, "Method configurations and thresholds were fixed before validation", 23,
         color="#46566B")
    for index, (title, values, labels, step) in enumerate(panels):
        left = 91 + (index % 2) * 755
        right = left + 610
        top = 216 + (index // 2) * 400
        bottom = top + 230
        axis_max = step * max(3, int(max(v for v in (values + f1 if index == 2 else values) if v is not None) / step) + 1)

        text(left - 48, top - 45, "ABCD"[index], 29, True)
        text((left + right) / 2, top - 45, title, 27, True)
        for value in range(0, axis_max + 1, step):
            y = bottom - 230 * value / axis_max
            line(left, y, right, y, "#DFE5EC")
            text(left - 12, y, str(value), 19, anchor="rm")
        line(left, top, left, bottom, ink, 2)
        line(left, bottom, right, bottom, ink, 2)

        if index == 2:
            text((left + right) / 2, top - 17, "Left: Precision     Right: F1 (lighter shade)", 18)
        for bar, ((_, name, setting, color), value, label) in enumerate(
                zip(METHODS, values, labels)):
            x = left + (bar + 0.5) * (right - left) / len(METHODS)
            bars = [(x, value, label.split("  ")[0], color)]
            if index == 2:
                rgb = ImageColor.getrgb(color)
                lighter = tuple(round(channel + (255 - channel) * 0.48) for channel in rgb)
                bars = [(x - 33, value, label, color),
                        (x + 33, f1[bar], f"{f1[bar]:.2f}%", lighter)]
            for center, height, annotation, fill in bars:
                y = bottom - 230 * (height or 0) / axis_max
                width = 22 if index == 2 else 36
                if bottom - y >= 1:
                    draw.rectangle((*point(center - width, y), *point(center + width, bottom - 1)), fill=fill)
                elif height is not None:
                    line(center - 16, bottom - 1, center + 16, bottom - 1, fill, 2)
                text(center, y - 14, annotation, 16 if index == 2 else 19, True)
            if index == 3:
                text(x, bottom + 19, f"n = {mixed[bar]['localization_n']}", 17)
            if index == 0:
                text(x, bottom + 19, label.split("  ")[1], 17, color="#46566B")
            text(x, bottom + 46, name, 19, True)
            text(x, bottom + 72, setting, 16, color="#46566B")

    text(760, 979, "FPR pools null_fixed and null_ctms. Recall, precision and F1 use mixed_ctms.",
         22, color="#46566B")
    text(760, 1014, "Localization MAE uses detected targets with known timing. CloneTrack-style uses first detection as a proxy.",
         21, color="#46566B")
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "validation_method_comparison.png"
    image.save(output, dpi=(300, 300))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_csv", type=Path, help="Path to dev_candidates.csv")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--validation-csv", type=Path, help="Also plot the validation method comparison")
    args = parser.parse_args()
    print(plot_sensitivity(args.results_csv, args.output_dir or args.results_csv.parent))
    if args.validation_csv:
        print(plot_validation(args.validation_csv, args.output_dir or args.validation_csv.parent))
