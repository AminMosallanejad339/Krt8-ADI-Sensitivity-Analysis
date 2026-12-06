#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
11_sample_contribution.py
Assess sample contribution to the reference cluster and best-enriched clusters.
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
INPUT_DIR = PROJECT_ROOT / "data" / "input"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "sample_contribution"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"
CELLINFO = INPUT_DIR / "GSE141259_HighResolution_cellinfo.csv.gz"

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

    # Load cellinfo (separator is tab)
    cellinfo = pd.read_csv(CELLINFO, sep="\t")
    cellinfo.columns = [c.strip() for c in cellinfo.columns]
    cellinfo["cell_barcode"] = cellinfo["cell_barcode"].astype(str)
    print(f"[INFO] cellinfo columns: {cellinfo.columns.tolist()}")
    print(f"[INFO] cellinfo shape: {cellinfo.shape}")

    # Map sample_id to adata.obs_names
    sample_map = dict(zip(cellinfo["cell_barcode"], cellinfo["sample_id"]))
    adata.obs["sample_id"] = [sample_map.get(b, "unknown") for b in adata.obs_names]
    print(f"[INFO] Sample distribution:")
    print(adata.obs["sample_id"].value_counts().to_string())

    # PCA + neighbors
    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
                    random_state=RANDOM_STATE, transformer="sklearn")

    # Reference clustering
    sc.tl.leiden(adata, resolution=REF_RES, random_state=RANDOM_STATE,
                 key_added="leiden_ref", flavor="igraph", n_iterations=2, directed=False)
    ref_clusters = adata.obs["leiden_ref"].astype(str).values
    ref_enr = enriched_clusters(ref_clusters, adi_mask)
    ref_id = ref_enr[0][0] if ref_enr else None
    ref_mask = (ref_clusters == ref_id)
    print(f"[INFO] Reference cluster: {ref_id}, n={int(ref_mask.sum())}")

    # Sample contribution to reference
    ref_samples = adata.obs.loc[ref_mask, "sample_id"].value_counts()
    ref_frac = ref_samples / ref_samples.sum()
    print(f"\n[INFO] Reference cluster sample contribution:")
    print(ref_frac.to_string())

    # Sample contribution to best-enriched cluster at each resolution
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
        best_mask = (clusters == best_id)

        best_samples = adata.obs.loc[best_mask, "sample_id"].value_counts()
        best_frac = best_samples / best_samples.sum()

        for sample_id in ref_samples.index.union(best_samples.index):
            all_records.append({
                "resolution": res,
                "sample_id": sample_id,
                "ref_count": int(ref_samples.get(sample_id, 0)),
                "ref_fraction": float(ref_frac.get(sample_id, 0.0)),
                "best_count": int(best_samples.get(sample_id, 0)),
                "best_fraction": float(best_frac.get(sample_id, 0.0)),
            })

    df = pd.DataFrame(all_records)
    df.to_csv(run_dir / "sample_contribution.csv", index=False)
    print(df.head(20).to_string(index=False))

    # Plot: sample contribution to reference
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ref_frac_sorted = ref_frac.sort_values(ascending=False)
    ax.bar(ref_frac_sorted.index, ref_frac_sorted.values)
    ax.set_ylabel("Fraction of reference cluster")
    ax.set_title("Sample contribution to reference cluster")
    ax.tick_params(axis="x", rotation=45)
    plt.tight_layout()
    plt.savefig(run_dir / "sample_contribution_reference.png", dpi=150)
    plt.close(fig)

    summary = {
        "input": str(IN_H5AD),
        "cellinfo": str(CELLINFO),
        "reference_resolution": REF_RES,
        "reference_cluster": ref_id,
        "n_reference_cells": int(ref_mask.sum()),
        "reference_sample_fractions": ref_frac.to_dict(),
        "results": df.to_dict(orient="records"),
        "timestamp": timestamp,
    }
    with open(run_dir / "sample_contribution_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\n=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
