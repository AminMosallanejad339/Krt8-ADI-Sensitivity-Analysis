#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
06_annotation_comparison.py
Compare three annotation strategies for Krt8+ADI-like cells:
  1. ANY marker > 1.0   (original script 02 logic)
  2. >= 2 markers > 1.0 (stricter)
  3. Mean marker score > 1.0 (score-based)
"""

import os
import json
from pathlib import Path
from datetime import datetime
from itertools import combinations

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "annotation_comparison"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"

# Markers used in script 02
KRT8_MARKERS = [
    "Krt8", "Krt18", "Krt7", "Krt19",
    "Sprr1a", "Areg", "Hbegf", "Tnfrsf12a", "Itgb6",
    "Cldn18", "Cldn4", "Cryab", "Cdkn1a",
]

THRESH = 1.0
N_JOBS = max(1, (os.cpu_count() or 4) - 2)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def to_dense(x):
    if hasattr(x, "toarray"):
        return x.toarray()
    if hasattr(x, "A"):
        return x.A
    return np.asarray(x)


def jaccard(a: set, b: set) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / len(a | b)


def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = OUTPUT_DIR / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Using {N_JOBS} cores")
    print(f"[INFO] Loading: {IN_H5AD}")
    adata = sc.read_h5ad(str(IN_H5AD))
    print(f"[INFO] Loaded shape: {adata.shape}")

    # Restrict to markers present in the dataset
    present = [g for g in KRT8_MARKERS if g in adata.var_names]
    print(f"[INFO] Markers present ({len(present)}/{len(KRT8_MARKERS)}): {present}")
    if len(present) < 5:
        raise RuntimeError(f"Too few markers present ({len(present)}).")

    X = to_dense(adata[:, present].X)
    print(f"[INFO] Expression matrix shape: {X.shape}")

    # -----------------------------------------------------------------------
    # Three annotation strategies
    # -----------------------------------------------------------------------
    # Strategy 1: original (ANY marker > THRESH)
    mask_any = np.any(X > THRESH, axis=1)

    # Strategy 2: at least 2 markers > THRESH
    n_markers = np.sum(X > THRESH, axis=1)
    mask_two = n_markers >= 2

    # Strategy 3: mean expression of markers > THRESH
    mean_score = X.mean(axis=1)
    mask_mean = mean_score > THRESH

    strategies = {
        "any_marker": mask_any,
        "two_or_more_markers": mask_two,
        "mean_score": mask_mean,
    }

    # Sets of cell indices
    sets = {k: set(np.where(v)[0]) for k, v in strategies.items()}

    # -----------------------------------------------------------------------
    # Summary per strategy
    # -----------------------------------------------------------------------
    summary_rows = []
    for name, mask in strategies.items():
        summary_rows.append({
            "strategy": name,
            "n_positive": int(mask.sum()),
            "n_negative": int((~mask).sum()),
            "fraction_positive": float(mask.mean()),
        })
    df_summary = pd.DataFrame(summary_rows)
    summary_path = run_dir / "annotation_strategy_summary.csv"
    df_summary.to_csv(summary_path, index=False)
    print(f"[INFO] Summary written: {summary_path}")
    print(df_summary.to_string(index=False))

    # -----------------------------------------------------------------------
    # Pairwise Jaccard
    # -----------------------------------------------------------------------
    pair_rows = []
    for a, b in combinations(strategies.keys(), 2):
        j = jaccard(sets[a], sets[b])
        inter = len(sets[a] & sets[b])
        union = len(sets[a] | sets[b])
        pair_rows.append({
            "strategy_A": a,
            "strategy_B": b,
            "jaccard": float(j),
            "intersection": inter,
            "union": union,
        })
    df_pairs = pd.DataFrame(pair_rows)
    pair_path = run_dir / "pairwise_jaccard.csv"
    df_pairs.to_csv(pair_path, index=False)
    print(f"[INFO] Pairwise Jaccard written: {pair_path}")
    print(df_pairs.to_string(index=False))

    # -----------------------------------------------------------------------
    # 3x3 overlap matrix (Jaccard) for heatmap
    # -----------------------------------------------------------------------
    names = list(strategies.keys())
    mat = np.zeros((len(names), len(names)))
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            mat[i, j] = jaccard(sets[a], sets[b])
    df_mat = pd.DataFrame(mat, index=names, columns=names)
    mat_path = run_dir / "jaccard_matrix.csv"
    df_mat.to_csv(mat_path)
    print(f"[INFO] Jaccard matrix written: {mat_path}")

    # Plot heatmap
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    im = ax.imshow(mat, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))
    ax.set_xticklabels(names, rotation=30, ha="right", fontsize=8)
    ax.set_yticklabels(names, fontsize=8)
    for i in range(len(names)):
        for j in range(len(names)):
            ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center",
                    color="white" if mat[i, j] < 0.6 else "black", fontsize=8)
    ax.set_title("Jaccard overlap between annotation strategies")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    plt.tight_layout()
    heat_path = run_dir / "jaccard_heatmap.png"
    plt.savefig(heat_path, dpi=200)
    plt.close(fig)
    print(f"[INFO] Heatmap written: {heat_path}")

    # -----------------------------------------------------------------------
    # Ambiguous cells: discordant across the three strategies
    # -----------------------------------------------------------------------
    all_positive = mask_any & mask_two & mask_mean
    all_negative = (~mask_any) & (~mask_two) & (~mask_mean)
    any_positive = mask_any | mask_two | mask_mean

    ambiguous_mask = any_positive & (~all_positive)
    n_ambiguous = int(ambiguous_mask.sum())

    print(f"[INFO] Cells positive in ALL three strategies: {int(all_positive.sum())}")
    print(f"[INFO] Cells negative in ALL three strategies: {int(all_negative.sum())}")
    print(f"[INFO] Ambiguous cells (discordant): {n_ambiguous}")

    # Save ambiguous cell summary
    amb_rows = []
    for name, mask in strategies.items():
        amb_rows.append({
            "strategy": name,
            "n_positive_in_ambiguous": int((mask & ambiguous_mask).sum()),
        })
    df_amb = pd.DataFrame(amb_rows)
    amb_path = run_dir / "ambiguous_cells_summary.csv"
    df_amb.to_csv(amb_path, index=False)
    print(f"[INFO] Ambiguous summary written: {amb_path}")

    # -----------------------------------------------------------------------
    # Optional: cross-tab with reference Krt8+ADI-like labels
    # -----------------------------------------------------------------------
    if "Krt8+ADI-like" in adata.obs:
        ref = (adata.obs["Krt8+ADI-like"] == "Krt8+ADI-like").values
        ref_set = set(np.where(ref)[0])
        ref_rows = []
        for name, mask in strategies.items():
            s = set(np.where(mask)[0])
            ref_rows.append({
                "strategy": name,
                "jaccard_vs_script02_labels": jaccard(ref_set, s),
                "intersection_with_script02": len(ref_set & s),
                "script02_only": len(ref_set - s),
                "strategy_only": len(s - ref_set),
            })
        df_ref = pd.DataFrame(ref_rows)
        ref_path = run_dir / "comparison_vs_script02_labels.csv"
        df_ref.to_csv(ref_path, index=False)
        print(f"[INFO] Comparison vs script02 labels written: {ref_path}")
        print(df_ref.to_string(index=False))

    # -----------------------------------------------------------------------
    # JSON summary
    # -----------------------------------------------------------------------
    summary = {
        "input": str(IN_H5AD),
        "markers_present": present,
        "threshold": THRESH,
        "strategies": {k: int(v.sum()) for k, v in strategies.items()},
        "pairwise_jaccard": df_pairs.to_dict(orient="records"),
        "n_ambiguous": n_ambiguous,
        "n_all_positive": int(all_positive.sum()),
        "n_all_negative": int(all_negative.sum()),
        "timestamp": timestamp,
    }
    json_path = run_dir / "annotation_comparison_summary.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"[INFO] JSON summary written: {json_path}")

    print("\n=== DONE ===")
    print(f"All outputs saved under: {run_dir}")


if __name__ == "__main__":
    main()
