# Krt8⁺ ADI Sensitivity Analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10](https://img.shields.io/badge/Python-3.10-blue.svg)](https://www.python.org/)
[![Scanpy](https://img.shields.io/badge/Scanpy-1.11.5-green.svg)](https://scanpy.readthedocs.io/)
[![Data: GEO](https://img.shields.io/badge/Data-GSE141259-orange.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259)

Methodological sensitivity analysis of the Krt8⁺ ADI-like cell population
in pulmonary fibrosis scRNA-seq data.

---

## Overview

- **Data source:** [GEO GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259)
  (High-resolution epithelial compartment; *Mus musculus*, bleomycin injury)
- **Analysis:** Leiden clustering sensitivity across seven resolutions
  (0.1–0.5) and comparison of three marker-based annotation strategies.
- **Key finding:** A high-overlap computational core persists across
  resolutions (Jaccard > 0.90 for the best-enriched cluster at resolutions
  0.15–0.5), but the estimated population size is highly sensitive to
  annotation strategy (83.4% → 58.2% → 13.1%). Cluster composition beyond
  the core is resolution-sensitive.

---

## Important caveat

This dataset does **not** contain the EGFP transgene used in the original
study (Peng et al., 2026). Annotation was therefore performed using **marker
gene expression**, not EGFP. The reference set and enriched clusters are
selected using the same marker-based criterion; Jaccard values should be
interpreted as **cluster-overlap stability conditional on the chosen
annotation definition**, not as annotation-independent biological stability.

A detailed discussion of limitations is provided in
[`doc/limitations.md`](doc/limitations.md) and in
[Issue #1](https://github.com/AminMosallanejad339/Krt8-ADI-Sensitivity-Analysis/issues/1).

---

## Full report

The complete project report is available at:

[`doc/Sensitivity_Analysis_Krt8_ADI_Population_Stability.md`](doc/Sensitivity_Analysis_Krt8_ADI_Population_Stability.md)

---

## Repository structure

```markdown



├── doc/          Project report and limitations note
├── scripts/      Python scripts (01–13) for normalization, annotation,
│                 clustering, sensitivity analysis, and supplementary analyses
├── outputs/      Summary tables (CSV/JSON) and analysis outputs
│   ├── final_figures/          Final report figures (Fig1–Fig6)
│   ├── annotation_comparison/
│   ├── sensitivity_analysis_v2/
│   ├── threshold_sweep/
│   ├── sprr1a_only/
│   ├── seed_stability/
│   ├── marker_expression/
│   ├── sample_contribution/
│   └── within_sample_fraction/
├── requirements.txt
├── LICENSE
└── README.md

```
---

## Requirements

- Python 3.10
- See [`requirements.txt`](requirements.txt) for package versions
  (Scanpy 1.11.5, SciPy 1.15.3, anndata 0.11.4, igraph 1.0.0, leidenalg 0.12.0,
  seaborn 0.13.2, matplotlib 3.10.9, pandas 2.3.3, numpy 2.2.6)

Install dependencies:

```bash
pip install -r requirements.txt
```

---

## Data

Raw data are available from GEO
([GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259)).
Processed `.h5ad` files are not included due to size limits.

To reproduce:

1. Download the **High-resolution epithelial compartment** subset of
   GSE141259 and place it in `data/input/`.
2. Install dependencies (see above).
3. Run scripts in this order:

```bash
python scripts/01_build_tulane_normalized.py
python scripts/02_label_krt8_adi_like.py
python scripts/run_fast.py            # wrapper around 03_leiden_umap_and_plots.py
python scripts/05_sensitivity_analysis_v2.py
python scripts/06_annotation_comparison.py
python scripts/07_threshold_sweep.py
python scripts/08_sprr1a_only.py
python scripts/09_seed_stability.py
python scripts/10_marker_expression.py
python scripts/11_sample_contribution.py
python scripts/13_within_sample_fraction.py
python scripts/12_make_figures.py     # run last
```

> **Note:** `run_fast.py` is a parallel execution wrapper (10 cores) around
> `03_leiden_umap_and_plots.py`; it does not perform a separate clustering
> step.

---

## Key results

| Metric                                        | Value                          |
| --------------------------------------------- | ------------------------------ |
| Best-enriched cluster (Jaccard vs. reference) | > 0.90 at resolutions 0.15–0.5 |
| Combined enriched clusters (Jaccard)          | 0.39–0.41 at resolutions ≥ 0.4 |
| Population size by annotation strategy        | 83.4% / 58.2% / 13.1%          |
| Annotation discordance                        | 70.3% of cells                 |
| Seed stability (mean pairwise Jaccard)        | 0.903 (range 0.858–0.955)      |
| *Sprr1a* positivity in reference cluster      | 20.9% vs. 1.6% in other cells  |
| Maximum single-sample contribution            | 6.3% of reference population   |
| Pooled within-condition fraction              | Injured 12.7% vs. control 0.8% |

---

## Limitations

The main methodological caveats are summarized in
[`doc/limitations.md`](doc/limitations.md). In brief:

- The dataset lacks the EGFP transgene used in Peng et al. (2026).
- The expression threshold (1.0 on log1p-normalized values) was inherited
  from the original script and is not independently optimized.
- The reference set and enriched clusters share the same marker-based
  annotation criterion.
- Seed stability was assessed only for Leiden clustering on a fixed PCA
  representation and neighbor graph.
- Sample-level comparisons are descriptive; cells are not independent
  biological replicates.
- Results are based on a single dataset.

---

## Citation

If you use this code, please cite:

- Peng F, Jiang C, Zheng Z, Aliyari S, et al. Transcriptomic
  signature-guided depletion of intermediate alveolar epithelial cells
  ameliorates pulmonary fibrosis in mice. *Nature Communications*.
  2026;17:1636. DOI: [10.1038/s41467-026-68354-y](https://doi.org/10.1038/s41467-026-68354-y)
- This repository (Amin Mosallanejad, 2026).

---

## License

This project is licensed under the MIT License — see
[`LICENSE`](LICENSE) for details.

---

## Contact

**Amin Mosallanejad**

- Email: mosallanejadamin1400@gmail.com
- GitHub: [@AminMosallanejad339](https://github.com/AminMosallanejad339)
- LinkedIn: [amin-mosallanejad](https://linkedin.com/in/amin-mosallanejad)

