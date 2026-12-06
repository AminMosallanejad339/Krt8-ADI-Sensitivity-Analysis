#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
07_threshold_sweep.py
Sweep annotation thresholds (0.5, 1.0, 1.5, 2.0) across three strategies.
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

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "threshold_sweep"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"

KRT8_MARKERS = [
    "Krt8","Krt18","Krt7","Krt19","Sprr1a","Areg","Hbegf",
    "Tnfrsf12a","Itgb6","Cldn18","Cldn4","Cryab","Cdkn1a",
]

THRESHOLDS = [0.5, 1.0, 1.5, 2.0]

def to_dense(x):
    if hasattr(x, "toarray"): return x.toarray()
    if hasattr(x, "A"): return x.A
    return np.asarray(x)

def jaccard(a, b):
    if not a and not b: return 1.0
    return len(a & b) / len(a | b)

def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = OUTPUT_DIR / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(str(IN_H5AD))
    present = [g for g in KRT8_MARKERS if g in adata.var_names]
    X = to_dense(adata[:, present].X)
    print(f"[INFO] Shape: {adata.shape}, markers: {len(present)}")

    records = []
    masks = {}
    for thresh in THRESHOLDS:
        any_mask = np.any(X > thresh, axis=1)
        two_mask = np.sum(X > thresh, axis=1) >= 2
        mean_mask = X.mean(axis=1) > thresh
        masks[thresh] = {"any": any_mask, "two": two_mask, "mean": mean_mask}

        for strat, mask in [("any", any_mask), ("two", two_mask), ("mean", mean_mask)]:
            records.append({
                "threshold": thresh, "strategy": strat,
                "n_positive": int(mask.sum()),
                "fraction_positive": float(mask.mean()),
            })

    df = pd.DataFrame(records)
    df.to_csv(run_dir / "threshold_sweep_summary.csv", index=False)
    print(df.to_string(index=False))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for strat in ["any", "two", "mean"]:
        sub = df[df["strategy"] == strat]
        ax.plot(sub["threshold"], sub["fraction_positive"], marker="o", label=strat)
    ax.set_xlabel("Threshold (log1p-normalized)")
    ax.set_ylabel("Fraction of positive cells")
    ax.set_title("Annotation threshold sweep")
    ax.legend()
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(run_dir / "threshold_sweep_curve.png", dpi=200)
    plt.close(fig)

    pair_rows = []
    for i, t1 in enumerate(THRESHOLDS):
        for t2 in THRESHOLDS[i+1:]:
            for strat in ["any", "two", "mean"]:
                s1 = set(np.where(masks[t1][strat])[0])
                s2 = set(np.where(masks[t2][strat])[0])
                pair_rows.append({
                    "strategy": strat, "threshold_A": t1, "threshold_B": t2,
                    "jaccard": jaccard(s1, s2),
                })
    df_pairs = pd.DataFrame(pair_rows)
    df_pairs.to_csv(run_dir / "threshold_pairwise_jaccard.csv", index=False)

    summary = {
        "input": str(IN_H5AD), "thresholds": THRESHOLDS,
        "results": df.to_dict(orient="records"),
        "pairwise": df_pairs.to_dict(orient="records"),
        "timestamp": timestamp,
    }
    with open(run_dir / "threshold_sweep_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\n=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
