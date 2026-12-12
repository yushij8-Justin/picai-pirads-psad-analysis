#!/usr/bin/env python3
"""Regenerate S5 aggregate figures from frozen S3/S4 outputs only."""

import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


PAPER = Path(__file__).resolve().parents[1]
FIGURES = PAPER / "05_figures"
FLOW_PATH = PAPER / "03_data/flow.json"
AUC_PATH = PAPER / "04_analysis/results/primary_auc.csv"
CENTERS = ("PCNN", "RUMC", "ZGT")
INK = "#223443"
BLUE = "#2C6173"
ORANGE = "#B45E38"
PALE = "#E9F1F3"
LINE = "#A7B7BD"


def load():
    flow = json.loads(FLOW_PATH.read_text(encoding="utf-8"))
    with AUC_PATH.open(newline="", encoding="utf-8") as fh:
        auc_rows = list(csv.DictReader(fh))
    assert tuple(r["center"] for r in auc_rows) == CENTERS + ("equal_center_mean",)
    assert flow["total_source_records"] == 1500
    assert sum(flow["centers"][c]["valid_outcome_patients"] for c in CENTERS) == int(auc_rows[-1]["n"])
    return flow, auc_rows


def save(fig, stem):
    fig.savefig(FIGURES / f"{stem}.png", dpi=300, facecolor="white")
    fig.savefig(FIGURES / f"{stem}.pdf", facecolor="white")
    plt.close(fig)


def box(ax, x, title, value, width=0.205):
    patch = FancyBboxPatch((x, 0.53), width, 0.23,
                           boxstyle="round,pad=0.012,rounding_size=0.02",
                           linewidth=1.2, edgecolor=BLUE, facecolor=PALE)
    ax.add_patch(patch)
    ax.text(x + width / 2, 0.665, title, ha="center", va="center",
            fontsize=11, color=INK)
    ax.text(x + width / 2, 0.585, f"n = {value:,}", ha="center", va="center",
            fontsize=16, color=INK, fontweight="bold")


def figure_flow(flow):
    c = flow["centers"]
    stages = [
        ("All MRI examinations", sum(c[k]["all_records"] for k in CENTERS)),
        ("Histopathology recorded", sum(c[k]["histopath_recorded"] for k in CENTERS)),
        ("Structural criteria met", sum(c[k]["structurally_eligible_records"] for k in CENTERS)),
        ("Final unique patients", sum(c[k]["valid_outcome_patients"] for k in CENTERS)),
    ]
    assert stages[0][1] == flow["total_source_records"]
    lost = [stages[i][1] - stages[i + 1][1] for i in range(3)]
    assert all(x >= 0 for x in lost)
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "axes.unicode_minus": False}):
        fig, ax = plt.subplots(figsize=(12, 6.7), layout="constrained")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        ax.text(0.5, 0.95, "PI-CAI cohort flow", ha="center", va="center",
                fontsize=17, fontweight="bold", color=INK)
        ax.text(0.5, 0.89, "Histopathology-verified, complete-case population",
                ha="center", fontsize=10.5, color=INK)
        xs = [0.025, 0.275, 0.525, 0.775]
        for x, (title, value) in zip(xs, stages):
            box(ax, x, title, value)
        captions = [f"{lost[0]:,} without recorded\ntissue sampling",
                    f"{lost[1]:,} without complete\nPSA, volume or PI-RADS",
                    f"{lost[2]:,} repeat examinations\nremoved"]
        for i, (n_lost, caption) in enumerate(zip(lost, captions)):
            assert n_lost >= 0
            start, end = xs[i] + .217, xs[i + 1] - .01
            ax.add_patch(FancyArrowPatch((start, .645), (end, .645),
                                         arrowstyle="-|>", mutation_scale=12,
                                         linewidth=1.2, color=INK))
            ax.text((start + end) / 2, .82, caption, ha="center", va="center",
                    fontsize=8.3, color=INK)
        ax.text(.5, .42, "Center-specific progression", ha="center", va="center",
                fontsize=12, fontweight="bold", color=INK)
        columns = ("Center", "All exams", "Histopathology", "Structural criteria", "Final patients", "ISUP >= 2")
        xcols = (.045, .255, .445, .645, .82, .965)
        for x, label in zip(xcols, columns):
            ax.text(x, .35, label, ha="left" if x == xcols[0] else "right",
                    va="center", fontsize=9, fontweight="bold", color=INK)
        for i, center in enumerate(CENTERS):
            row = c[center]
            y = .285 - i * .07
            vals = (center, row["all_records"], row["histopath_recorded"],
                    row["structurally_eligible_records"], row["valid_outcome_patients"], row["positive"])
            for x, val in zip(xcols, vals):
                ax.text(x, y, str(val), ha="left" if x == xcols[0] else "right",
                        va="center", fontsize=9.5, color=INK)
        ax.plot([.04, .965], [.315, .315], color=LINE, lw=.8)
        ax.text(.04, .038, "Outcome unavailable after selection: 0; no cross-center duplicate patients.",
                ha="left", va="center", fontsize=9.2, color=INK)
        save(fig, "figure1_cohort_flow")


def figure_auc(rows):
    labels = ("PCNN", "RUMC", "ZGT", "Equal-center mean")
    y_positions = (3, 2, 1, 0)
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "axes.unicode_minus": False}):
        fig, (ax, label_ax) = plt.subplots(1, 2, figsize=(10.3, 5.5),
                                         gridspec_kw={"width_ratios": [3.1, 1.9]},
                                         layout="constrained")
        fig.suptitle("Incremental discrimination after adding calculated PSA density",
                     x=.5, fontsize=14, fontweight="bold", color=INK)
        ax.axvline(0, color=INK, lw=1.2, zorder=1)
        ax.axvline(.03, color=LINE, lw=1, ls="--", zorder=1)
        for i, (row, y) in enumerate(zip(rows, y_positions)):
            effect = float(row["auc_difference"])
            lower = float(row["auc_difference_ci_low"])
            upper = float(row["auc_difference_ci_high"])
            assert lower <= effect <= upper
            color = ORANGE if i == 3 else BLUE
            marker = "D" if i == 3 else "o"
            ax.plot([lower, upper], [y, y], color=color, lw=2.0,
                    solid_capstyle="round", zorder=3)
            ax.plot([lower, lower], [y-.09, y+.09], color=color, lw=1.2, zorder=3)
            ax.plot([upper, upper], [y-.09, y+.09], color=color, lw=1.2, zorder=3)
            ax.scatter([effect], [y], marker=marker, s=80 if i == 3 else 65,
                       facecolor=color, edgecolor="white", linewidth=.8, zorder=4)
            label_ax.text(.02, y, f"{effect:+.3f}  ({lower:+.3f}, {upper:+.3f})",
                          ha="left", va="center", fontsize=9.5, color=INK)
        ax.set_yticks(y_positions)
        ax.set_yticklabels([f"{label}  (n={int(row['n'])})" for label, row in zip(labels, rows)],
                           fontsize=10)
        ax.set_xlim(-.03, .085)
        ax.set_ylim(-.65, 3.65)
        label_ax.set_xlim(0, 1)
        label_ax.set_ylim(-.65, 3.65)
        label_ax.axis("off")
        label_ax.text(.02, 3.5, "AUC difference (95% CI)",
                      ha="left", va="center", fontsize=9.5, fontweight="bold", color=INK)
        ax.set_xticks([-.02, 0, .02, .04, .06, .08])
        ax.set_xlabel("Paired AUC difference", fontsize=10)
        ax.grid(axis="x", color="#D8E0E3", linewidth=.6)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=8)
        save(fig, "figure2_auc_difference")


def main():
    FIGURES.mkdir(parents=True, exist_ok=True)
    flow, rows = load()
    figure_flow(flow)
    figure_auc(rows)
    manifest = {
        "status": "provisional_manuscript_figures; target_journal_not_selected",
        "source_files": {
            "figure1_cohort_flow": str(FLOW_PATH.relative_to(PAPER)),
            "figure2_auc_difference": str(AUC_PATH.relative_to(PAPER)),
        },
        "source_sha256": {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in (FLOW_PATH, AUC_PATH)},
        "export": "PNG 300 dpi, opaque white background; vector PDF",
        "uncertainty": "Figure 2 uses 95% patient-level bootstrap percentile intervals from frozen S4 output",
        "missing_values": "No plotted AUC difference or cohort-flow value is missing",
        "scripts": ["05_figures/make_figures.py"],
    }
    (FIGURES / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Created Figure 1 cohort flow and Figure 2 paired AUC difference (PNG + PDF).")


if __name__ == "__main__":
    main()
