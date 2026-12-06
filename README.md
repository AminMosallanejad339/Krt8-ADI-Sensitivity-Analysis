# Krt8+ ADI Sensitivity Analysis

This repository contains the code and results for a methodological sensitivity analysis of the Krt8+ ADI cell population in pulmonary fibrosis scRNA-seq data.

## Overview
- **Data source:** GEO accession [GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259)
- **Analysis:** Leiden clustering sensitivity across resolutions (0.1–0.5) and annotation strategies.
- **Key finding:** A high-overlap computational core persists across resolutions, but population size is highly sensitive to annotation strategy.

## Repository Structure
- `scripts/`: Python scripts for normalization, annotation, clustering, and supplementary analyses.
- `figures/`: Final report figures (Fig1–Fig6).
- `results/`: Summary tables (CSV/JSON).

## Requirements
See `requirements.txt`. Main packages: scanpy, scipy, anndata, igraph, leidenalg.

## Data Download
The raw data are available from GEO (GSE141259). Processed `.h5ad` files are not included due to size limits. To reproduce:
1. Download GSE141259 data and place in `data/input/`.
2. Run scripts in order (01 → 13).

## Citation
If you use this code, please cite:
- Peng et al., *Nature Communications*, 2026.
- This repository.

## Contact
Amin Mosallanejad  
[LinkedIn](https://linkedin.com/in/amin-mosallanejad) | [Portfolio](https://aminmosallanejad339.github.io)
