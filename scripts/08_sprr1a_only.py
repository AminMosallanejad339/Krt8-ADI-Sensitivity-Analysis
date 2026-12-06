#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08_sprr1a_only.py
Sprr1a-only annotation and sensitivity analysis.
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
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "sprr1a_only"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"

SPRR1A = "Sprr1a"
THRESH = 1.0
REF_RES = 0.17
RESOLUTIONS = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5]
N_PCS, N_NEIGHBORS, RANDOM_STATE = 30, 15, 0
ENRICH_THRESH = 0.1

def to_dense(x):
    if hasattr(x, "toarray"): return x.toarray()
    if hasattr(x, "A"): return x.A
    return np.asarray(x)

def jaccard(a, b):
    if not a and not b: return 1.0
    return len(a & b) / len(a | b)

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
    if SPRR1A not in adata.var_names:
        raise RuntimeError(f"{SPRR1A} not in var_names")

    x = to_dense(adata[:, SPRR1A].X).ravel()
    adi_mask = x > THRESH
    print(f"[INFO] Sprr1a+ cells: {int(adi_mask.sum())} ({adi_mask.mean():.2%})")

    adata.obs["Sprr1a_pos"] = pd.Categorical(np.where(adi_mask, "Sprr1a+", "Sprr1a-"))

    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
                    random_state=RANDOM_STATE, transformer="sklearn")

    sc.tl.leiden(adata, resolution=REF_RES, random_state=RANDOM_STATE,
                 key_added="leiden_ref", flavor="igraph", n_iterations=2, directed=False)
    ref_clusters = adata.obs["leiden_ref"].astype(str).values
    ref_enr = enriched_clusters(ref_clusters, adi_mask)
    print(f"[INFO] Reference enriched clusters: {[(c, round(f,3)) for c,_,_,f in ref_enr]}")
    if not ref_enr:
        raise RuntimeError("No enriched clusters at reference resolution.")
    ref_ids = [c for c,_,_,_ in ref_enr]
    ref_cells = set(np.where(np.isin(ref_clusters, ref_ids))[0])
    print(f"[INFO] Reference set: {len(ref_cells)} cells")

    records = []
    for res in RESOLUTIONS:
        key = f"leiden_res{str(res).replace('.', '')}"
        sc.tl.leiden(adata, resolution=res, random_state=RANDOM_STATE,
                     key_added=key, flavor="igraph", n_iterations=2, directed=False)
        clusters = adata.obs[key].astype(str).values
        enr = enriched_clusters(clusters, adi_mask)
        if not enr:
            records.append({"resolution": res, "n_clusters": len(set(clusters)),
                            "n_enriched_clusters": 0, "jaccard_best": 0.0, "jaccard_enriched": 0.0})
            continue
        enr_ids = [c for c,_,_,_ in enr]
        enr_cells = set(np.where(np.isin(clusters, enr_ids))[0])
        best = max(enr, key=lambda t: t[3])
        best_cells = set(np.where(clusters == best[0])[0])
        records.append({
            "resolution": res, "n_clusters": len(set(clusters)),
            "n_enriched_clusters": len(enr_ids),
            "jaccard_best": float(jaccard(ref_cells, best_cells)),
            "jaccard_enriched": float(jaccard(ref_cells, enr_cells)),
        })
        print(f"  res={res}: n_clusters={len(set(clusters))}, "
              f"J(best)={records[-1]['jaccard_best']:.3f}, "
              f"J(enriched)={records[-1]['jaccard_enriched']:.3f}")

    df = pd.DataFrame(records)
    df.to_csv(run_dir / "sprr1a_only_summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(df["resolution"], df["jaccard_best"], marker="o", label="Jaccard(best)")
    ax.plot(df["resolution"], df["jaccard_enriched"], marker="s", label="Jaccard(enriched)")
    ax.axhline(0.7, color="gray", ls="--", lw=1)
    ax.set_xlabel("Leiden resolution"); ax.set_ylabel("Jaccard")
    ax.set_ylim(0, 1.05); ax.set_title("Sprr1a-only: stability across resolutions")
    ax.legend(); ax.grid(alpha=0.3); plt.tight_layout()
    plt.savefig(run_dir / "sprr1a_stability_curve.png", dpi=200); plt.close(fig)

    with open(run_dir / "sprr1a_only_summary.json", "w") as f:
        json.dump({"input": str(IN_H5AD), "threshold": THRESH,
                   "n_sprr1a_pos": int(adi_mask.sum()),
                   "reference_resolution": REF_RES,
                   "n_reference_cells": len(ref_cells),
                   "results": df.to_dict(orient="records"),
                   "timestamp": timestamp}, f, indent=2, default=str)
    print(f"\n=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
