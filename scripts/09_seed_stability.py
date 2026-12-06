#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
09_seed_stability.py
Leiden clustering with multiple random seeds (0..4) at resolution 0.17.
"""

import os, json
from pathlib import Path
from datetime import datetime
from itertools import combinations

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "seed_stability"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"
KRT8_MARKERS = ["Krt8","Krt18","Krt7","Krt19","Sprr1a","Areg","Hbegf",
                "Tnfrsf12a","Itgb6","Cldn18","Cldn4","Cryab","Cdkn1a"]
THRESH = 1.0
RES = 0.17
SEEDS = [0, 1, 2, 3, 4]
N_PCS, N_NEIGHBORS = 30, 15
ENRICH_THRESH = 0.9

def to_dense(x):
    if hasattr(x, "toarray"): return x.toarray()
    if hasattr(x, "A"): return x.A
    return np.asarray(x)

def jaccard(a, b):
    if not a and not b: return 1.0
    return len(a & b) / len(a | b)

def enriched_mask(clusters, adi_mask, thresh=ENRICH_THRESH):
    out = np.zeros(len(clusters), dtype=bool)
    for cl in sorted(set(clusters)):
        m = (clusters == cl)
        n = int(m.sum()); na = int((m & adi_mask).sum())
        if n and (na / n) > thresh:
            out |= m
    return out

def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = OUTPUT_DIR / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(str(IN_H5AD))
    present = [g for g in KRT8_MARKERS if g in adata.var_names]
    X = to_dense(adata[:, present].X)
    adi_mask = np.any(X > THRESH, axis=1)
    print(f"[INFO] Shape: {adata.shape}, ADI: {int(adi_mask.sum())}")

    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
                    random_state=0, transformer="sklearn")

    sets = {}
    for seed in SEEDS:
        key = f"leiden_seed{seed}"
        sc.tl.leiden(adata, resolution=RES, random_state=seed,
                     key_added=key, flavor="igraph", n_iterations=2, directed=False)
        clusters = adata.obs[key].astype(str).values
        m = enriched_mask(clusters, adi_mask)
        sets[seed] = set(np.where(m)[0])
        print(f"  seed={seed}: n_clusters={len(set(clusters))}, enriched_cells={int(m.sum())}")

    rows = []
    for s1, s2 in combinations(SEEDS, 2):
        rows.append({"seed_A": s1, "seed_B": s2,
                     "jaccard": jaccard(sets[s1], sets[s2])})
    df = pd.DataFrame(rows)
    df.to_csv(run_dir / "seed_pairwise_jaccard.csv", index=False)
    print(df.to_string(index=False))

    mat = np.zeros((len(SEEDS), len(SEEDS)))
    for i, s1 in enumerate(SEEDS):
        for j, s2 in enumerate(SEEDS):
            mat[i, j] = jaccard(sets[s1], sets[s2])
    df_mat = pd.DataFrame(mat, index=SEEDS, columns=SEEDS)
    df_mat.to_csv(run_dir / "seed_jaccard_matrix.csv")

    fig, ax = plt.subplots(figsize=(5, 4.5))
    im = ax.imshow(mat, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(SEEDS))); ax.set_yticks(range(len(SEEDS)))
    ax.set_xticklabels(SEEDS); ax.set_yticklabels(SEEDS)
    for i in range(len(SEEDS)):
        for j in range(len(SEEDS)):
            ax.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center",
                    color="white" if mat[i,j] < 0.6 else "black", fontsize=8)
    ax.set_title(f"Seed stability at resolution={RES}")
    fig.colorbar(im, ax=ax, fraction=0.046)
    plt.tight_layout()
    plt.savefig(run_dir / "seed_jaccard_heatmap.png", dpi=200)
    plt.close(fig)

    with open(run_dir / "seed_stability_summary.json", "w") as f:
        json.dump({"resolution": RES, "seeds": SEEDS,
                   "pairwise": df.to_dict(orient="records"),
                   "mean_jaccard": float(df["jaccard"].mean()),
                   "min_jaccard": float(df["jaccard"].min()),
                   "timestamp": timestamp}, f, indent=2, default=str)
    print(f"\nMean pairwise Jaccard: {df['jaccard'].mean():.3f}")
    print(f"=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
