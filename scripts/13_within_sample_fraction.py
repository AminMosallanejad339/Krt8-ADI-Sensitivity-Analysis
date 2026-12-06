#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
13_within_sample_fraction.py
Compute within-sample fraction of reference cluster per sample.
"""

import os, json
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
import scanpy as sc

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
INPUT_DIR = PROJECT_ROOT / "data" / "input"
OUTPUT_DIR = PROJECT_ROOT / "outputs" / "within_sample_fraction"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

IN_H5AD = PROCESSED_DIR / "adata_tulane_normalized_labeled.h5ad"
CELLINFO = INPUT_DIR / "GSE141259_HighResolution_cellinfo.csv.gz"

REF_RES = 0.17
N_PCS, N_NEIGHBORS, RANDOM_STATE = 30, 15, 0
ENRICH_THRESH = 0.9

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

    cellinfo = pd.read_csv(CELLINFO, sep="\t")
    cellinfo.columns = [c.strip() for c in cellinfo.columns]
    cellinfo["cell_barcode"] = cellinfo["cell_barcode"].astype(str)
    sample_map = dict(zip(cellinfo["cell_barcode"], cellinfo["sample_id"]))
    adata.obs["sample_id"] = [sample_map.get(b, "unknown") for b in adata.obs_names]

    sc.pp.pca(adata, n_comps=N_PCS, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS,
                    random_state=RANDOM_STATE, transformer="sklearn")
    sc.tl.leiden(adata, resolution=REF_RES, random_state=RANDOM_STATE,
                 key_added="leiden_ref", flavor="igraph", n_iterations=2, directed=False)
    ref_clusters = adata.obs["leiden_ref"].astype(str).values
    ref_enr = enriched_clusters(ref_clusters, adi_mask)
    ref_id = ref_enr[0][0] if ref_enr else None
    ref_mask = (ref_clusters == ref_id)

    all_samples = adata.obs["sample_id"].value_counts()
    ref_samples = adata.obs.loc[ref_mask, "sample_id"].value_counts()

    rows = []
    for sample_id in all_samples.index:
        total = int(all_samples[sample_id])
        ref_count = int(ref_samples.get(sample_id, 0))
        rows.append({
            "sample_id": sample_id,
            "total_cells": total,
            "reference_cells": ref_count,
            "contribution_to_reference_pct": 100 * ref_count / int(ref_mask.sum()),
            "within_sample_fraction_pct": 100 * ref_count / total if total else 0.0,
        })
    df = pd.DataFrame(rows).sort_values("contribution_to_reference_pct", ascending=False)
    df.to_csv(run_dir / "within_sample_fraction.csv", index=False)
    print(df.to_string(index=False))

    # Group by condition (D = injured, NC = control)
    df["condition"] = df["sample_id"].apply(lambda s: "control" if s.startswith("NC") else "injured")
    agg = df.groupby("condition").agg({
        "total_cells": "sum",
        "reference_cells": "sum",
    })
    agg["contribution_to_reference_pct"] = 100 * agg["reference_cells"] / int(ref_mask.sum())
    agg["within_sample_fraction_pct"] = 100 * agg["reference_cells"] / agg["total_cells"]
    agg.to_csv(run_dir / "within_sample_fraction_by_condition.csv")
    print("\nBy condition:")
    print(agg.to_string())

    print(f"\n=== DONE ===\nOutputs: {run_dir}")

if __name__ == "__main__":
    main()
