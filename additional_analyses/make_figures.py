#!/usr/bin/env python3
"""Draw revised PI-CAI figures from the frozen aggregate outputs.

Usage:
    python make_figures.py --paper /path/to/paper --out /path/to/figures

The paper directory must contain 03_data/flow.json and
04_analysis/results/primary_auc.csv. This layout used Matplotlib 3.11.2.
No patient-level data are read or written.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

CENTERS = ("PCNN", "RUMC", "ZGT")
EQUAL = "equal_center_mean"
FLOW = "03_data/flow.json"
AUC = "04_analysis/results/primary_auc.csv"
INK = "#172F40"
TEAL = "#205D73"
ORANGE = "#B45322"
RULE = "#93A9B3"
LIGHT = "#EAF2F5"
WIDTH = 190 / 25.4 * 72  # 190 mm expressed in points


def read_inputs(paper):
    flow = json.loads((paper / FLOW).read_text(encoding="utf-8"))
    with (paper / AUC).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert tuple(r["center"] for r in rows) == CENTERS + (EQUAL,)
    sites = flow["centers"]
    assert set(sites) == set(CENTERS)
    fields = ("all_records", "histopath_recorded", "identifiers_available",
              "psa_available", "volume_positive", "pirads_valid",
              "structurally_eligible_records", "selected_patients",
              "valid_outcome_patients", "positive", "negative")
    total = {field: sum(sites[c][field] for c in CENTERS) for field in fields}
    assert total["all_records"] == flow["total_source_records"]
    assert flow["cross_center_unique_patients_excluded"] == 0
    for row in rows:
        data = total if row["center"] == EQUAL else sites[row["center"]]
        counts = [data[field] for field in fields[:9]]
        assert counts == sorted(counts, reverse=True)
        # Revisit the labels if a new release has additional reasons for exclusions.
        assert data["histopath_recorded"] == data["identifiers_available"]
        assert data["volume_positive"] == data["pirads_valid"] == data["structurally_eligible_records"]
        assert data["selected_patients"] == data["valid_outcome_patients"] == int(row["n"])
        assert data["positive"] == int(row["positive"])
        assert data["negative"] == int(row["negative"])
        assert data["positive"] + data["negative"] == int(row["n"])
        effect = float(row["auc_difference"])
        assert math.isclose(effect, float(row["auc_plus_density"]) - float(row["auc_pirads"]), abs_tol=1e-12)
        assert float(row["auc_difference_ci_low"]) <= effect <= float(row["auc_difference_ci_high"])
    assert math.isclose(sum(float(r["auc_difference"]) for r in rows[:-1]) / len(CENTERS),
                        float(rows[-1]["auc_difference"]), abs_tol=1e-12)
    return sites, total, rows


def canvas(height):
    fig = plt.figure(figsize=(WIDTH / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(height, 0)
    ax.axis("off")
    return fig, ax


def label(ax, x, y, text, size=10, align="left", bold=False, color=INK):
    ax.text(x, y, text, fontsize=size, ha=align, va="center", color=color,
            fontweight="bold" if bold else "normal", zorder=6)


def line(ax, x1, y1, x2, y2, color=RULE, width=.65, style="-", zorder=2):
    ax.plot((x1, x2), (y1, y2), color=color, lw=width, ls=style,
            solid_capstyle="butt", zorder=zorder)


def arrow(ax, x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=10, lw=.95, color=INK,
                                 shrinkA=0, shrinkB=0, zorder=4))


def save(fig, output):
    fig.savefig(output, format="pdf", facecolor="white",
                metadata={"CreationDate": None, "ModDate": None,
                          "Creator": f"Matplotlib {matplotlib.__version__}"})
    plt.close(fig)


def flow_figure(sites, total, out):
    fig, ax = canvas(407)
    stages = [("MRI examinations", "all_records"),
              ("With recorded tissue sampling", "histopath_recorded"),
              ("With valid PSA", "psa_available"),
              ("Eligible examinations", "structurally_eligible_records"),
              ("Unique patients", "valid_outcome_patients")]
    lost = ["No recorded tissue sampling", "Missing or invalid PSA",
            "Missing or invalid prostate volume", "Repeat examinations"]
    ys = [22, 75, 128, 181, 234]
    left, right, center = 6, 262, 134
    for i, ((title, key), y) in enumerate(zip(stages, ys)):
        last = i == len(stages)-1
        fill = TEAL if last else LIGHT
        ink = "white" if last else INK
        ax.add_patch(Rectangle((left, y-16), right-left, 32, ec=TEAL, fc=fill, lw=.8))
        label(ax, 59, y, f"{total[key]:,}", 12.2, "right", True, ink)
        line(ax, 69, y-10, 69, y+10, "white" if last else RULE, .7)
        label(ax, 80, y, title, 10.25, bold=last, color=ink)
        if not last:
            ym = (y + ys[i+1]) / 2
            arrow(ax, center, y+16.3, center, ys[i+1]-16.4)
            arrow(ax, center, ym, 291, ym)
            loss = total[key] - total[stages[i+1][1]]
            label(ax, 325, ym, f"{loss:,}", 10.9, "right", True)
            label(ax, 336, ym, lost[i], 10)
    label(ax, 301, ys[0], "Examinations excluded", 10, bold=True)
    line(ax, 300, ys[0]+11.5, WIDTH-6, ys[0]+11.5, INK, .8)

    # Keep the two denominators distinct throughout the center breakdown.
    columns = (("All", "all_records"), ("Tissue sampled", "histopath_recorded"),
               ("Eligible", "structurally_eligible_records"),
               ("Included", "valid_outcome_patients"), ("ISUP ≥ 2", "positive"))
    positions = (108, 205, 300, 399, 491)
    line(ax, 6, 266, WIDTH-6, 266, INK, .95)
    label(ax, 203.5, 279, "MRI examinations", 10.1, "center", True)
    label(ax, 444.5, 279, "Patients", 10.1, "center", True)
    line(ax, 66, 290, 341, 290)
    line(ax, 355, 290, WIDTH-6, 290)
    label(ax, 11, 302, "Center", 9.7, bold=True)
    for x, (title, _) in zip(positions, columns):
        label(ax, x, 302, title, 9.7, "center", True)
    line(ax, 6, 313, WIDTH-6, 313, INK, .7)
    for i, c in enumerate(CENTERS + ("Total",)):
        last = c == "Total"
        n = total if last else sites[c]
        y = 324 + 21.5*i
        if last:
            line(ax, 6, y-11, WIDTH-6, y-11)
        label(ax, 11, y, c, 10.0, bold=last)
        for x, (_, key) in zip(positions, columns):
            label(ax, x, y, f"{n[key]:,}", 10, "center", last)
    line(ax, 6, 401, WIDTH-6, 401, INK, .95)
    save(fig, out / "Figure_1.pdf")


def formatted(n, digits):
    return f"{n:.{digits}f}".replace("-", "−")


def auc_figure(rows, out):
    fig, ax = canvas(223)
    left, right = 161, 369
    start, end = -.025, .075

    def x(v):
        assert start <= v <= end
        return left + (v - start) * (right-left) / (end-start)

    line(ax, 6, 5, WIDTH-6, 5, INK, .9)
    label(ax, 9, 18, "Held-out center", 9.9, bold=True)
    label(ax, 135, 18, "Patients", 9.9, "center", True)
    label(ax, 452.5, 18, "Difference (95% CI)", 9.9, "center", True)
    line(ax, 6, 31, WIDTH-6, 31, INK, .75)
    ax.add_patch(Rectangle((6, 139), WIDTH-12, 36, ec="none", fc=LIGHT, zorder=0))
    line(ax, 6, 139, WIDTH-6, 139, RULE, .7)
    line(ax, x(0), 31, x(0), 175, INK, .95)
    line(ax, x(.03), 31, x(.03), 175, "#596F79", .95, (0, (4, 3)))
    for i, row in enumerate(rows):
        y = 49 + 36*i
        mean = row["center"] == EQUAL
        text = "Equal-center mean" if mean else row["center"]
        label(ax, 9, y, text, 9.45 if mean else 10, bold=mean)
        label(ax, 135, y, row["n"], 10, "center", mean)
        estimate, lo, hi = (float(row[col]) for col in ("auc_difference",
                                                         "auc_difference_ci_low",
                                                         "auc_difference_ci_high"))
        color = ORANGE if mean else TEAL
        line(ax, x(lo), y, x(hi), y, color, 1.75, zorder=4)
        for endpt in (lo, hi):
            line(ax, x(endpt), y-4.7, x(endpt), y+4.7, color, 1.2, zorder=4)
        ax.scatter([x(estimate)], [y], s=58 if mean else 52, marker="D" if mean else "o",
                   facecolor=color, edgecolor="white", linewidth=.85, zorder=5)
        est, low, high = (formatted(v, 4 if mean else 3) for v in (estimate, lo, hi))
        label(ax, 452.5, y, f"{est} ({low} to {high})", 9.25 if mean else 9.65, "center", mean)
    line(ax, left, 175, right, 175, INK, .8)
    for v in (-.02, 0, .02, .04, .06):
        line(ax, x(v), 175, x(v), 179, INK, .85)
        label(ax, x(v), 188, formatted(v, 2) if v else "0", 9.2, "center")
    label(ax, (left+right) / 2, 208, "Paired AUC difference", 10.1, "center")
    save(fig, out / "Figure_2.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, required=True,
                        help="Study root containing 03_data and 04_analysis")
    parser.add_argument("--out", type=Path, required=True,
                        help="Output directory for the two vector PDFs")
    args = parser.parse_args()
    sites, total, rows = read_inputs(args.paper)
    args.out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "pdf.use14corefonts": False, "text.usetex": False,
                         "savefig.bbox": None}):
        flow_figure(sites, total, args.out)
        auc_figure(rows, args.out)
    for item in (args.paper / FLOW, args.paper / AUC,
                 args.out / "Figure_1.pdf", args.out / "Figure_2.pdf"):
        print(hashlib.sha256(item.read_bytes()).hexdigest(), item)


if __name__ == "__main__":
    main()
