#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
10_marker_expression.py
Compare expression of Krt8, Krt18, Sprr1a across:
  - Reference cluster (cluster 2 at res=0.17)
  - Best-enriched cluster at each resolution
  - Other cells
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
import seaborn as sns

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "marker_expression"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"

MARKERS = ["Krt8", "Krt18", "Sprr1a"]
REF_RES = 0.17
RESOLUTIONS = [0.15, 0.2, 0.25, 0.3, 0.4, 0.5]
N_PCS, N_NEIGHBORS, RANDOM_STATE = 30, 15, 0
ENRICH_THRESH = 0.9

def to_dense(x):
    if hasattr(x, "toarray"): return x.toarray()
    if hasattr(x, "A"): return x.A
    return np.asarray(x)

def enriched_clusters(clusters, adi_mask, thresh=ENRICH_THRESH):
    out = []
    for cl in sorted(set(clusters)):
        m = (clusters == cl)
        n = int(m.sum()); na = int((m & adi_mask).sum())
        frac = na / n if n else 0.0
        if frac > thresh:
            out.append((cl, n, na, frac))
    return out

def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = OUTPUT_DIR / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(str(IN_H5AD))
    adi_mask = (adata.obs["Krt8+ADI-like"] == "Krt8+ADI-like").values

    present = [m for m in MARKERS if m in adata.var_names]
    print(f"[INFO] Markers present: {present}")

    # PCA + neighbors (once)
    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
                    random_state=RANDOM_STATE, transformer="sklearn")

    # Reference clustering at REF_RES
    sc.tl.leiden(adata, resolution=REF_RES, random_state=RANDOM_STATE,
                 key_added="leiden_ref", flavor="igraph", n_iterations=2, directed=False)
    ref_clusters = adata.obs["leiden_ref"].astype(str).values
    ref_enr = enriched_clusters(ref_clusters, adi_mask)
    ref_id = ref_enr[0][0] if ref_enr else None
    print(f"[INFO] Reference cluster: {ref_id}")

    # Build groups for each resolution
    all_records = []
    for res in RESOLUTIONS:
        key = f"leiden_res{str(res).replace('.', '')}"
        sc.tl.leiden(adata, resolution=res, random_state=RANDOM_STATE,
                     key_added=key, flavor="igraph", n_iterations=2, directed=False)
        clusters = adata.obs[key].astype(str).values
        enr = enriched_clusters(clusters, adi_mask)
        if not enr:
            continue
        best = max(enr, key=lambda t: t[3])
        best_id = best[0]

        groups = {
            "reference_cluster": (ref_clusters == ref_id),
            f"best_cluster_res{res}": (clusters == best_id),
            "other_cells": ~((ref_clusters == ref_id) | (clusters == best_id)),
        }

        for gname, gmask in groups.items():
            n_cells = int(gmask.sum())
            for marker in present:
                x = to_dense(adata[gmask, marker].X).ravel()
                all_records.append({
                    "resolution": res,
                    "group": gname,
                    "marker": marker,
                    "n_cells": n_cells,
                    "mean_expression": float(x.mean()),
                    "median_expression": float(np.median(x)),
                    "pct_positive_1.0": float((x > 1.0).mean()),
                    "pct_positive_2.0": float((x > 2.0).mean()),
                })

    df = pd.DataFrame(all_records)
    df.to_csv(run_dir / "marker_expression_summary.csv", index=False)
    print(df.head(20).to_string(index=False))

    # Violin plots: one figure per resolution
    for res in RESOLUTIONS:
        sub = df[df["resolution"] == res]
        if sub.empty:
            continue
        fig, axes = plt.subplots(1, len(present), figsize=(4*len(present), 4))
        if len(present) == 1:
            axes = [axes]
        for ax, marker in zip(axes, present):
            msub = sub[sub["marker"] == marker]
            groups = msub["group"].unique()
            data = []
            labels = []
            for g in groups:
                gmask = None
                if g == "reference_cluster":
                    gmask = (ref_clusters == ref_id)
                elif g.startswith("best_cluster_res"):
                    gmask = (adata.obs[f"leiden_res{str(res).replace('.', '')}"].astype(str).values ==
                             max(enriched_clusters(adata.obs[f"leiden_res{str(res).replace('.', '')}"].astype(str).values, adi_mask), key=lambda t: t[3])[0])
                else:
                    gmask = ~((ref_clusters == ref_id) | (adata.obs[f"leiden_res{str(res).replace('.', '')}"].astype(str).values ==
                             max(enriched_clusters(adata.obs[f"leiden_res{str(res).replace('.', '')}"].astype(str).values, adi_mask), key=lambda t: t[3])[0]))
                x = to_dense(adata[gmask, marker].X).ravel()
                data.append(x)
                labels.append(g)
            ax.violinplot(data, showmeans=True, showmedians=False)
            ax.set_xticks(range(1, len(labels)+1))
            ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=7)
            ax.set_ylabel("log1p-normalized expression")
            ax.set_title(f"{marker} (res={res})")
        plt.tight_layout()
        plt.savefig(run_dir / f"violin_res{res}.png", dpi=150)
        plt.close(fig)

    # Summary JSON
    summary = {
        "input": str(IN_H5AD),
        "markers": present,
        "reference_resolution": REF_RES,
        "reference_cluster": ref_id,
        "results": df.to_dict(orient="records"),
        "timestamp": timestamp,
    }
    with open(run_dir / "marker_expression_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\n=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
