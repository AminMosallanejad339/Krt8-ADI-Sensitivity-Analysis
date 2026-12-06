#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
12_make_figures.py
Generate publication-quality figures for the final report.
"""

import os, json
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = PROJECT_ROOT / "outputs"
FIG_DIR = PROJECT_ROOT / "outputs" / "final_figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Figure 1: Main sensitivity analysis (2 panels)
# ---------------------------------------------------------------------------
def fig1_main_sensitivity():
    # Panel A: Stability curve
    v2_dir = sorted((OUTPUTS / "sensitivity_analysis_v2").glob("*"))[-1]
    df = pd.read_csv(v2_dir / "sensitivity_v2_summary.csv")

    fig = plt.figure(figsize=(12, 4.5))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.2, 1])

    # Panel A: Jaccard(best) and Jaccard(enriched)
    ax1 = fig.add_subplot(gs[0])
    ax1.plot(df["resolution"], df["jaccard_ref_vs_best_cluster"],
             marker="o", linewidth=2, markersize=7, label="Jaccard vs. best cluster")
    ax1.plot(df["resolution"], df["jaccard_ref_vs_enriched"],
             marker="s", linewidth=2, markersize=7, label="Jaccard vs. all enriched clusters")
    ax1.axhline(0.7, color="gray", linestyle="--", linewidth=1, label="0.7 threshold")
    ax1.axvline(0.17, color="red", linestyle=":", linewidth=1, label="Reference res (0.17)")
    ax1.set_xlabel("Leiden resolution", fontsize=11)
    ax1.set_ylabel("Jaccard similarity", fontsize=11)
    ax1.set_ylim(0, 1.05)
    ax1.set_title("A. Stability of Krt8+ ADI core across resolutions", fontsize=11, loc="left")
    ax1.legend(loc="lower right", fontsize=8)
    ax1.grid(alpha=0.3)

    # Panel B: Number of clusters
    ax2 = fig.add_subplot(gs[1])
    ax2.plot(df["resolution"], df["n_clusters"], marker="o", color="tab:purple",
             linewidth=2, markersize=7)
    ax2.set_xlabel("Leiden resolution", fontsize=11)
    ax2.set_ylabel("Number of clusters", fontsize=11)
    ax2.set_title("B. Number of Leiden clusters vs. resolution", fontsize=11, loc="left")
    ax2.grid(alpha=0.3)

    plt.tight_layout()
    out = FIG_DIR / "Fig1_main_sensitivity.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 2: Annotation strategy comparison (2 panels)
# ---------------------------------------------------------------------------
def fig2_annotation_comparison():
    ac_dir = sorted((OUTPUTS / "annotation_comparison").glob("*"))[-1]
    mat = pd.read_csv(ac_dir / "jaccard_matrix.csv", index_col=0)

    fig = plt.figure(figsize=(10, 4.5))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1, 1.2])

    # Panel A: Heatmap
    ax1 = fig.add_subplot(gs[0])
    im = ax1.imshow(mat.values, cmap="viridis", vmin=0, vmax=1)
    ax1.set_xticks(range(len(mat.columns)))
    ax1.set_yticks(range(len(mat.index)))
    ax1.set_xticklabels(mat.columns, rotation=30, ha="right", fontsize=9)
    ax1.set_yticklabels(mat.index, fontsize=9)
    for i in range(len(mat)):
        for j in range(len(mat)):
            ax1.text(j, i, f"{mat.values[i,j]:.2f}", ha="center", va="center",
                    color="white" if mat.values[i,j] < 0.6 else "black", fontsize=9)
    ax1.set_title("A. Jaccard overlap between annotation strategies", fontsize=11, loc="left")
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)

    # Panel B: Bar chart of positive fractions
    ax2 = fig.add_subplot(gs[1])
    summary = pd.read_csv(ac_dir / "annotation_strategy_summary.csv")
    colors = ["tab:red", "tab:orange", "tab:green"]
    bars = ax2.bar(summary["strategy"], summary["fraction_positive"] * 100, color=colors, alpha=0.8)
    ax2.set_ylabel("Fraction of positive cells (%)", fontsize=11)
    ax2.set_ylim(0, 100)
    ax2.set_title("B. Population size per strategy", fontsize=11, loc="left")
    for bar, val in zip(bars, summary["fraction_positive"] * 100):
        ax2.text(bar.get_x() + bar.get_width()/2, val + 1.5, f"{val:.1f}%",
                 ha="center", va="bottom", fontsize=10)
    ax2.tick_params(axis="x", rotation=15)
    ax2.grid(axis="y", alpha=0.3)

    plt.tight_layout()
    out = FIG_DIR / "Fig2_annotation_comparison.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 3: Supplementary analyses (3 panels)
# ---------------------------------------------------------------------------
def fig3_supplementary():
    fig = plt.figure(figsize=(15, 4.5))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.2, 1.2, 1])

    # Panel A: Threshold sweep
    ts_dir = sorted((OUTPUTS / "threshold_sweep").glob("*"))[-1]
    ts = pd.read_csv(ts_dir / "threshold_sweep_summary.csv")
    ax1 = fig.add_subplot(gs[0])
    for strat, color in zip(["any", "two", "mean"], ["tab:red", "tab:orange", "tab:green"]):
        sub = ts[ts["strategy"] == strat]
        ax1.plot(sub["threshold"], sub["fraction_positive"] * 100, marker="o",
                 color=color, linewidth=2, markersize=6, label=strat)
    ax1.set_xlabel("Threshold (log1p-normalized)", fontsize=11)
    ax1.set_ylabel("Fraction of positive cells (%)", fontsize=11)
    ax1.set_title("A. Threshold sweep", fontsize=11, loc="left")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.3)

    # Panel B: Sprr1a-only sensitivity
    sp_dir = sorted((OUTPUTS / "sprr1a_only").glob("*"))[-1]
    sp = pd.read_csv(sp_dir / "sprr1a_only_summary.csv")
    ax2 = fig.add_subplot(gs[1])
    ax2.plot(sp["resolution"], sp["jaccard_best"], marker="o", linewidth=2,
             markersize=6, label="Jaccard(best)", color="tab:blue")
    ax2.plot(sp["resolution"], sp["jaccard_enriched"], marker="s", linewidth=2,
             markersize=6, label="Jaccard(enriched)", color="tab:cyan")
    ax2.axhline(0.7, color="gray", linestyle="--", linewidth=1)
    ax2.set_xlabel("Leiden resolution", fontsize=11)
    ax2.set_ylabel("Jaccard similarity", fontsize=11)
    ax2.set_title("B. Sprr1a-only analysis", fontsize=11, loc="left")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)
    ax2.set_ylim(0, 1.05)

    # Panel C: Seed stability heatmap
    sd_dir = sorted((OUTPUTS / "seed_stability").glob("*"))[-1]
    seed_mat = pd.read_csv(sd_dir / "seed_jaccard_matrix.csv", index_col=0)
    ax3 = fig.add_subplot(gs[2])
    im = ax3.imshow(seed_mat.values, cmap="viridis", vmin=0, vmax=1)
    ax3.set_xticks(range(len(seed_mat.columns)))
    ax3.set_yticks(range(len(seed_mat.index)))
    ax3.set_xticklabels(seed_mat.columns, fontsize=9)
    ax3.set_yticklabels(seed_mat.index, fontsize=9)
    for i in range(len(seed_mat)):
        for j in range(len(seed_mat)):
            ax3.text(j, i, f"{seed_mat.values[i,j]:.2f}", ha="center", va="center",
                     color="white" if seed_mat.values[i,j] < 0.6 else "black", fontsize=9)
    ax3.set_title("C. Seed stability (res=0.17)", fontsize=11, loc="left")
    fig.colorbar(im, ax=ax3, fraction=0.046, pad=0.04)

    plt.tight_layout()
    out = FIG_DIR / "Fig3_supplementary.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 4: Marker expression (3 panels, one per marker)
# ---------------------------------------------------------------------------
def fig4_marker_expression():
    me_dir = sorted((OUTPUTS / "marker_expression").glob("*"))[-1]
    df = pd.read_csv(me_dir / "marker_expression_summary.csv")

    markers = ["Krt8", "Krt18", "Sprr1a"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

    for ax, marker in zip(axes, markers):
        sub = df[(df["marker"] == marker) & (df["resolution"] == 0.15)]
        groups = sub["group"].tolist()
        means = sub["mean_expression"].tolist()
        pct_pos = sub["pct_positive_1.0"].tolist()

        x = np.arange(len(groups))
        bars = ax.bar(x, means, color=["tab:red", "tab:orange", "tab:gray"], alpha=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(["Reference\ncluster", "Best cluster\n(res=0.15)", "Other cells"], fontsize=9)
        ax.set_ylabel("Mean expression (log1p)", fontsize=11)
        ax.set_title(f"{marker}", fontsize=12, loc="left")
        ax.grid(axis="y", alpha=0.3)

        # Add percentage labels
        for bar, pct in zip(bars, pct_pos):
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.05,
                    f"{pct*100:.0f}% >1.0", ha="center", va="bottom", fontsize=8)

    plt.suptitle("Figure 4. Marker expression across cell groups (resolution = 0.15)",
                 fontsize=13, y=1.02)
    plt.tight_layout()
    out = FIG_DIR / "Fig4_marker_expression.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")

# ---------------------------------------------------------------------------
# Figure 5: Sample contribution (2 panels)
# ---------------------------------------------------------------------------
def fig5_sample_contribution():
    sc_dir = sorted((OUTPUTS / "sample_contribution").glob("*"))[-1]
    df = pd.read_csv(sc_dir / "sample_contribution.csv")
    ref_df = df[df["resolution"] == 0.15][["sample_id", "ref_count", "ref_fraction"]].drop_duplicates()
    ref_df = ref_df.sort_values("ref_fraction", ascending=False)

    fig, axes = plt.subplots(1, 2, figsize=(14, 4.5))

    # Panel A: Reference cluster sample contribution
    ax1 = axes[0]
    colors = ["tab:red" if "NC" in s else "tab:blue" for s in ref_df["sample_id"]]
    bars = ax1.bar(range(len(ref_df)), ref_df["ref_fraction"] * 100, color=colors, alpha=0.8)
    ax1.set_xticks(range(len(ref_df)))
    ax1.set_xticklabels(ref_df["sample_id"], rotation=90, fontsize=7)
    ax1.set_ylabel("Contribution to reference cluster (%)", fontsize=11)
    ax1.set_title("A. Sample contribution to reference cluster", fontsize=11, loc="left")
    ax1.axhline(5, color="gray", linestyle="--", linewidth=1, alpha=0.5)
    ax1.grid(axis="y", alpha=0.3)
    legend_elements = [Patch(facecolor="tab:blue", label="D-series (injured)"),
                       Patch(facecolor="tab:red", label="NC-series (control)")]
    ax1.legend(handles=legend_elements, fontsize=8, loc="upper right")

    # Panel B: Reference vs. best cluster (res=0.15)
    ax2 = axes[1]
    sub = df[df["resolution"] == 0.15].sort_values("ref_fraction", ascending=False)
    x = np.arange(len(sub))
    width = 0.4
    ax2.bar(x - width/2, sub["ref_fraction"] * 100, width, label="Reference", color="tab:blue", alpha=0.8)
    ax2.bar(x + width/2, sub["best_fraction"] * 100, width, label="Best cluster (res=0.15)", color="tab:orange", alpha=0.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(sub["sample_id"], rotation=90, fontsize=7)
    ax2.set_ylabel("Sample fraction (%)", fontsize=11)
    ax2.set_title("B. Reference vs. best cluster (res=0.15)", fontsize=11, loc="left")
    ax2.legend(fontsize=8)
    ax2.grid(axis="y", alpha=0.3)

    plt.tight_layout()
    out = FIG_DIR / "Fig5_sample_contribution.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# ---------------------------------------------------------------------------
# Figure 6: Summary schematic (conceptual, evidence-aligned)
# ---------------------------------------------------------------------------
def fig6_summary_schematic():
    fig, ax = plt.subplots(figsize=(13, 7))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Three evidence domains
    columns = [
        {
            "x": 0.035,
            "title": "POPULATION DEFINITION",
            "color": "#4C72B0",
            "items": [
                (
                    "High-overlap core",
                    "Best-cluster Jaccard: 0.900–0.979\n"
                    "across resolutions 0.15–0.50"
                ),
                (
                    "Annotation dependence",
                    "Positive fraction: 83.4% (any-marker)\n"
                    "to 13.1% (mean-score)"
                ),
            ],
        },
        {
            "x": 0.355,
            "title": "COMPUTATIONAL ROBUSTNESS",
            "color": "#55A868",
            "items": [
                (
                    "Resolution sensitivity",
                    "Combined enriched-set Jaccard:\n"
                    "0.392 at res 0.40; 0.412 at res 0.50"
                ),
                (
                    "Seed stability",
                    "Mean pairwise Jaccard: 0.903\n"
                    "Range: 0.858–0.955"
                ),
            ],
        },
        {
            "x": 0.675,
            "title": "SAMPLE CONTRIBUTION",
            "color": "#8172B3",
            "items": [
                (
                    "Sample representation",
                    "Maximum contribution by one sample:\n"
                    "6.3% of the reference cluster"
                ),
                (
                    "Control representation",
                    "Each control sample contributed\n"
                    "approximately 0.2–0.3% of the reference"
                ),
            ],
        },
    ]

    box_w = 0.29
    box_h = 0.23
    y_positions = [0.55, 0.27]

    for col in columns:
        x = col["x"]

        ax.text(
            x + box_w / 2, 0.88, col["title"],
            ha="center", va="center",
            fontsize=10, fontweight="bold",
            color=col["color"]
        )

        for idx, (heading, detail) in enumerate(col["items"]):
            y = y_positions[idx]

            rect = plt.Rectangle(
                (x, y), box_w, box_h,
                facecolor=col["color"],
                alpha=0.13,
                edgecolor=col["color"],
                linewidth=1.6
            )
            ax.add_patch(rect)

            ax.text(
                x + box_w / 2, y + box_h * 0.70,
                heading,
                ha="center", va="center",
                fontsize=10, fontweight="bold"
            )

            ax.text(
                x + box_w / 2, y + box_h * 0.34,
                detail,
                ha="center", va="center",
                fontsize=8.5,
                linespacing=1.4
            )

    # Interpretation caveat
    ax.text(
        0.5, 0.12,
        "Interpretation: Results support a high-overlap computational core, "
        "while population boundaries depend on annotation strategy and "
        "clustering resolution.",
        ha="center", va="center",
        fontsize=9.5, wrap=True,
        bbox=dict(
            boxstyle="round,pad=0.6",
            facecolor="#F2F2F2",
            edgecolor="#888888",
            linewidth=0.8
        )
    )

    ax.text(
        0.5, 0.035,
        "Jaccard comparisons are conditional on the marker-defined reference "
        "annotation and do not establish an independent biological cell type.",
        ha="center", va="center",
        fontsize=8, style="italic", color="#555555"
    )

    ax.set_title(
        "Figure 6. Summary of computational sensitivity analyses",
        fontsize=14, fontweight="bold", pad=18
    )

    out = FIG_DIR / "Fig6_summary_schematic.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    print("Generating publication-quality figures...")
    fig1_main_sensitivity()
    fig2_annotation_comparison()
    fig3_supplementary()
    fig4_marker_expression()
    fig5_sample_contribution()
    fig6_summary_schematic()
    print(f"\nAll figures saved to: {FIG_DIR}")

if __name__ == "__main__":
    main()
