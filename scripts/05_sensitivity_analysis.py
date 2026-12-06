#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
05_sensitivity_analysis_v2.py
Sensitivity analysis with cluster-based reference set.

Reference set = cells in clusters enriched for Krt8+ADI-like at resolution=0.17.
Jaccard is computed between this reference and enriched clusters at each resolution.
"""

import os
import json
from pathlib import Path
from datetime import datetime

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
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "sensitivity_analysis_v2"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"

REF_RES = 0.17
RESOLUTIONS = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5]

N_PCS = 30
N_NEIGHBORS = 15
RANDOM_STATE = 0
N_JOBS = max(1, (os.cpu_count() or 4) - 2)

# Enrichment threshold: a cluster is "enriched" if >50% of its cells are Krt8+ADI-like
ENRICHMENT_THRESHOLD = 0.5

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def jaccard(a: set, b: set) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / len(a | b)


def enriched_clusters(clusters, adi_mask, threshold=ENRICHMENT_THRESHOLD):
    """Return list of cluster IDs where fraction of ADI cells > threshold."""
    out = []
    for cl in sorted(set(clusters)):
        cl_mask = (clusters == cl)
        n_cells = int(cl_mask.sum())
        n_adi = int((cl_mask & adi_mask).sum())
        frac = n_adi / n_cells if n_cells else 0.0
        if frac > threshold:
            out.append((cl, n_cells, n_adi, frac))
    return out


def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = OUTPUT_DIR / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Using {N_JOBS} cores")
    adata = sc.read_h5ad(str(IN_H5AD))
    print(f"[INFO] Loaded shape: {adata.shape}")

    # ADI mask from marker-based annotation (used ONLY for enrichment, not as reference)
    adi_mask = (adata.obs["Krt8+ADI-like"] == "Krt8+ADI-like").values

    # -----------------------------------------------------------------------
    # 1. PCA + neighbors (once)
    # -----------------------------------------------------------------------
    print("[INFO] Computing PCA ...")
    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    print("[INFO] Computing neighbors ...")
    sc.pp.neighbors(
        adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
        random_state=RANDOM_STATE, transformer="sklearn",
    )

    # -----------------------------------------------------------------------
    # 2. Reference clustering at REF_RES
    # -----------------------------------------------------------------------
    print(f"[INFO] Reference Leiden at resolution={REF_RES}")
    sc.tl.leiden(
        adata, resolution=REF_RES, random_state=RANDOM_STATE,
        key_added="leiden_ref", flavor="igraph", n_iterations=2, directed=False,
    )
    ref_clusters = adata.obs["leiden_ref"].astype(str).values
    ref_enriched = enriched_clusters(ref_clusters, adi_mask)
    print(f"[INFO] Reference enriched clusters (>{ENRICHMENT_THRESHOLD:.0%} ADI): "
          f"{[(c, f'{f:.3f}') for c, _, _, f in ref_enriched]}")

    if not ref_enriched:
        raise RuntimeError("No enriched clusters found at reference resolution.")

    # Reference set = cells in enriched clusters at REF_RES
    ref_ids = [c for c, _, _, _ in ref_enriched]
    ref_mask = np.isin(ref_clusters, ref_ids)
    ref_cells = set(np.where(ref_mask)[0])
    print(f"[INFO] Reference set size (cluster-based): {len(ref_cells)} cells")

    # -----------------------------------------------------------------------
    # 3. Scan resolutions
    # -----------------------------------------------------------------------
    records = []
    for res in RESOLUTIONS:
        key = f"leiden_res{str(res).replace('.', '')}"
        print(f"[INFO] Leiden at resolution={res} -> {key}")
        sc.tl.leiden(
            adata, resolution=res, random_state=RANDOM_STATE,
            key_added=key, flavor="igraph", n_iterations=2, directed=False,
        )
        clusters = adata.obs[key].astype(str).values
        enr = enriched_clusters(clusters, adi_mask)

        if not enr:
            records.append({
                "resolution": res, "n_clusters": len(set(clusters)),
                "n_enriched_clusters": 0, "n_enriched_cells": 0,
                "jaccard_ref_vs_enriched": 0.0,
                "best_cluster_id": None, "best_cluster_fraction_adi": 0.0,
                "best_cluster_n_cells": 0, "jaccard_ref_vs_best_cluster": 0.0,
            })
            continue

        # All enriched clusters
        enr_ids = [c for c, _, _, _ in enr]
        enr_mask = np.isin(clusters, enr_ids)
        enr_cells = set(np.where(enr_mask)[0])

        # Best-enriched cluster (highest ADI fraction)
        best = max(enr, key=lambda x: x[3])
        best_id, best_n, best_adi, best_frac = best
        best_mask = (clusters == best_id)
        best_cells = set(np.where(best_mask)[0])

        jac_enr = jaccard(ref_cells, enr_cells)
        jac_best = jaccard(ref_cells, best_cells)

        records.append({
            "resolution": res,
            "n_clusters": len(set(clusters)),
            "n_enriched_clusters": len(enr_ids),
            "n_enriched_cells": int(enr_mask.sum()),
            "jaccard_ref_vs_enriched": float(jac_enr),
            "best_cluster_id": best_id,
            "best_cluster_fraction_adi": float(best_frac),
            "best_cluster_n_cells": int(best_mask.sum()),
            "jaccard_ref_vs_best_cluster": float(jac_best),
        })
        print(f"    -> n_clusters={len(set(clusters))}, "
              f"n_enriched={len(enr_ids)}, "
              f"Jaccard(enriched)={jac_enr:.3f}, "
              f"Jaccard(best)={jac_best:.3f}")

    # -----------------------------------------------------------------------
    # 4. Save results
    # -----------------------------------------------------------------------
    df = pd.DataFrame(records)
    df.to_csv(run_dir / "sensitivity_v2_summary.csv", index=False)
    print(f"[INFO] Summary: {run_dir / 'sensitivity_v2_summary.csv'}")

    # Plot
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(df["resolution"], df["jaccard_ref_vs_enriched"],
            marker="s", label="Jaccard vs. enriched clusters")
    ax.plot(df["resolution"], df["jaccard_ref_vs_best_cluster"],
            marker="o", label="Jaccard vs. best-enriched cluster")
    ax.axhline(0.7, color="gray", linestyle="--", linewidth=1, label="0.7 threshold")
    ax.axvline(REF_RES, color="red", linestyle=":", linewidth=1,
               label=f"Reference res={REF_RES}")
    ax.set_xlabel("Leiden resolution")
    ax.set_ylabel("Jaccard similarity")
    ax.set_ylim(0, 1.05)
    ax.set_title("Cluster-based stability of Krt8+ADI-like population")
    ax.legend(loc="best", fontsize=8)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(run_dir / "stability_curve_v2.png", dpi=200)
    plt.close(fig)
    print(f"[INFO] Figure: {run_dir / 'stability_curve_v2.png'}")

    # JSON
    summary = {
        "input": str(IN_H5AD),
        "reference_resolution": REF_RES,
        "reference_set_definition": "cells in enriched clusters at REF_RES",
        "enrichment_threshold": ENRICHMENT_THRESHOLD,
        "n_reference_cells": len(ref_cells),
        "resolutions": RESOLUTIONS,
        "results": df.to_dict(orient="records"),
        "timestamp": timestamp,
    }
    with open(run_dir / "sensitivity_v2_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)

    print("\n=== DONE ===")
    print(f"Outputs: {run_dir}")


if __name__ == "__main__":
    main()
