# Sensitivity Analysis of Krt8⁺ ADI Cell Population Stability in Pulmonary Fibrosis scRNA-seq Data

**A Methodological Note**

**Prepared for:** Dr. Shahram Aliyari, Institute of Pathology, Heidelberg University  
**Prepared by:** [Amin Mosallaneja]  
**Date:** December 2026  
**Project Duration:** 6 weeks  
**Data Source:** GEO accession [GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259) (High-resolution epithelial compartment)

---

## Abstract

**Background:** The intermediate alveolar epithelial cell population (Krt8⁺ ADI) has been identified as a targetable driver of pulmonary fibrosis in mice (Peng et al., *Nature Communications*, 2026). However, the robustness of this population to parametric choices in single-cell RNA sequencing (scRNA-seq) analysis has not been systematically evaluated.

**Methods:** Using publicly available scRNA-seq data from GSE141259 (High-resolution epithelial compartment; 32,559 cells, 18,952 genes after filtering), we performed a multi-parameter sensitivity analysis. Leiden clustering was run at seven resolutions (0.1–0.5). Three annotation strategies were compared. Cluster stability was quantified using the Jaccard index against a cluster-based reference set (>90% marker-defined Krt8⁺ ADI-like cells at resolution 0.17). The reference set is itself defined using the same marker-based criterion; therefore, Jaccard values are interpreted as cluster-overlap stability conditional on the chosen annotation definition, not as annotation-independent biological stability.

**Results:** The analysis identified a **high-overlap computational core**, operationally defined as the best-enriched cluster at each resolution. **The best-enriched cluster showed Jaccard similarity of approximately 0.90 or higher** relative to the reference set at resolutions 0.15–0.5. **No cluster met the enrichment criterion at resolution 0.1.** Beyond this core, cluster composition was resolution-sensitive: at resolutions ≥0.4, the combined set of all enriched clusters showed Jaccard values of 0.39–0.41. Annotation strategy strongly affected the estimated population size (83.4% → 58.2% → 13.1%), and 70.3% of cells showed discordance across at least one classification strategy. **Because the positive-cell sets were nested (`mean_score` ⊂ `two_or_more_markers` ⊂ `any_marker`), the observed discordance primarily reflects differences in classification stringency rather than disagreement among three independent annotation systems.** Supplementary analyses showed that the `any_marker` strategy remained relatively permissive across thresholds. With the neighbor graph held constant, Leiden clustering showed relative robustness across five random seeds (mean pairwise Jaccard = 0.903; range = 0.858–0.955). *Sprr1a* expression was enriched in the reference cluster (20.9% positive vs. 1.6% in other cells). The reference cluster included cells from multiple samples, with no single sample contributing more than 6.3% of the total reference population. Pooled within-condition reference-cluster fractions were higher in injured samples (12.7%) than in controls (0.8%), although substantial heterogeneity was observed across injured samples (2.8%–25.5%). **These condition-level differences are descriptive and were not statistically tested.**

**Conclusions:** The marker-defined Krt8⁺ ADI-like population contains a high-overlap computational core across the tested Leiden resolutions. However, the estimated population size is strongly dependent on the annotation strategy, while cluster composition beyond the high-overlap core is resolution-sensitive. Future studies should explicitly document and justify their annotation strategy.

**Keywords:** scRNA-seq, pulmonary fibrosis, Krt8⁺ ADI cells, sensitivity analysis, Leiden clustering, annotation robustness

---

## 1. Introduction

### 1.1 Background

Pulmonary fibrosis is a progressive and irreversible lung disease characterized by excessive extracellular matrix deposition and distortion of lung architecture. Despite advances in understanding its pathogenesis, effective therapies remain limited. Recent single-cell transcriptomic studies have identified transitional alveolar epithelial cell states — particularly Krt8⁺ intermediate alveolar epithelial cells (ADI) — as potential drivers of fibrogenesis.

Peng et al. (*Nature Communications*, 2026) used scRNA-seq in a bleomycin mouse model to identify injury-associated transitional alveolar epithelial cell states. Using Leiden clustering at resolution 0.17, they defined a Krt8⁺ ADI population characterized by *Sprr1a*, *Krt8*, and *Krt18* expression. Targeted depletion of *Sprr1a*⁺ cells using RNA-sensing technology attenuated fibrosis in bleomycin-injured mice, providing functional evidence for the biological relevance of this population (Peng et al., 2026).

The analysis code for this study is publicly available on GitHub (repository: `Shahram-Bioinfo/scRNAseq-egfp-krt8-adi`).

### 1.2 Knowledge Gap

The choice of Leiden resolution 0.17 is a parametric decision. It is well established in the scRNA-seq literature that clustering results are sensitive to algorithm selection and parameter values (Kiselev et al., 2019; Freytag et al., 2018). However, no systematic evaluation exists of whether the Krt8⁺ ADI population persists across a range of resolutions, or whether its boundaries and size are stable under alternative annotation strategies.

This gap is scientifically important for three reasons:

1. **Biological interpretation:** If the population appears only at a specific resolution, it may represent an artifact of arbitrary partitioning rather than a genuine biological state.
2. **Translational relevance:** The Krt8⁺ ADI population is being pursued as a therapeutic target. Its reliability as a target depends on its robustness.
3. **Methodological practice:** Guidance is needed for future studies aiming to identify and target similar transitional states.

### 1.3 Research Question and Hypothesis

**Research question:** Is the marker-defined Krt8⁺ ADI-like population identified in the scRNA-seq analysis of pulmonary fibrosis (Peng et al., 2026) robust to variation in Leiden clustering resolution and annotation strategy?

**Hypothesis:** The marker-defined Krt8⁺ ADI-like population is expected to remain identifiable across most tested Leiden resolutions, although its detectability, estimated size, and cluster boundaries may vary with clustering resolution and annotation strategy. The expression distributions of *Krt8*, *Krt18*, and *Sprr1a* are expected to provide complementary evidence for characterizing the high-overlap core.

### 1.4 Objectives

- **Aim 1:** Adaptation and Assessment of the Published Computational Workflow on an Independent Dataset.
- **Aim 2:** Perform sensitivity analysis of Leiden clustering resolution (0.1–0.5) using a cluster-based reference set.
- **Aim 3:** Compare three annotation strategies for Krt8⁺ ADI identification.
- **Aim 4 (supplementary):** Assess threshold sensitivity, marker specificity (*Sprr1a*-only), seed stability, marker expression, sample contribution, and within-sample enrichment.

---

## 2. Methods

### 2.1 Data Source

| Item                   | Specification                                                |
| ---------------------- | ------------------------------------------------------------ |
| GEO accession          | [GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259) |
| Organism               | *Mus musculus*                                               |
| Tissue                 | Lung                                                         |
| Dataset subset         | High-resolution epithelial compartment                       |
| Experimental model     | Bleomycin-induced lung injury                                |
| Technology             | Drop-seq                                                     |
| Study design           | Longitudinal injury time course with saline controls         |
| Cells analyzed         | 32,559                                                       |
| Genes before filtering | 24,051                                                       |
| Genes after filtering  | 18,952                                                       |

**Important limitation:** The GSE141259 dataset does not contain the EGFP transgene used in the original study. In Peng et al., EGFP was used to identify Krt8⁺ ADI cells via the CellREADR system. Therefore, in this project, annotation was performed based on **marker gene expression**, not EGFP. The original study's data are available under GEO accession [GSE311198](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311198) (raw sequencing data, which were beyond the scope of this project).

**Dataset context:** GSE141259 is an independent longitudinal bleomycin-injury dataset with a high-resolution epithelial-cell component. Although it provides relevant biological context for evaluating injury-associated epithelial states, it is not the same dataset as the EGFP-labeled scRNA-seq data generated in the Peng et al. study.

### 2.2 Computational Environment

| Item             | Specification                                           |
| ---------------- | ------------------------------------------------------- |
| Operating system | Windows                                                 |
| Python           | 3.10 (Conda environment: `krt8-sensitivity`)            |
| Scanpy           | 1.11.5                                                  |
| SciPy            | 1.15.3                                                  |
| anndata          | 0.11.4                                                  |
| igraph           | 1.0.0                                                   |
| leidenalg        | 0.12.0                                                  |
| Parallelization  | `n_jobs = 10` (execution setting; not a Scanpy default) |
| Random seed      | 0 (primary analysis)                                    |

### 2.3 Analytical Pipeline

```
Raw data (GSE141259, HighResolution subset)
    ↓
Script 01: Normalization and filtering
    ↓ (adata_tulane_normalized.h5ad)
Script 02: Krt8+ADI-like annotation (np.any approach)
    ↓ (adata_tulane_normalized_labeled.h5ad)
Script 03: Leiden clustering (resolution=0.17) + UMAP
    ↓
run_fast.py: Parallel wrapper around Script 03 (10 cores)
    ↓
Script 05_v2: Resolution sensitivity analysis (cluster-based reference)
    ↓
Script 06: Annotation strategy comparison
    ↓
Script 07: Threshold sweep (supplementary)
    ↓
Script 08: Sprr1a-only analysis (supplementary)
    ↓
Script 09: Seed stability (supplementary)
    ↓
Script 10: Marker expression profiling (supplementary)
    ↓
Script 11: Sample contribution analysis (supplementary)
    ↓
Script 13: Within-sample fraction analysis (supplementary)
    ↓
Script 12: Final report figures
```

**Note:** Script 03 builds the primary neighbor graph and Leiden clustering. `run_fast.py` is a parallel execution wrapper that runs Script 03 with 10 cores; it does not perform a separate or independent clustering step.

### 2.4 Annotation Strategies

Three annotation strategies were compared, all applied to log1p-normalized expression values (`normalize_total(target_sum=1e4)` followed by `log1p`).

**Threshold scale:** At this scale, a log1p-normalized expression threshold of 1.0 corresponds to a normalized expression value of approximately **1.72 counts per 10,000 total counts**. This should not be interpreted as a fixed raw-count threshold, because the corresponding raw count depends on each cell's library size.

| Strategy              | Logic                               | Positive cells |
| --------------------- | ----------------------------------- | -------------- |
| `any_marker`          | Any of 13 markers > 1.0             | 27,159 (83.4%) |
| `two_or_more_markers` | ≥2 markers > 1.0                    | 18,936 (58.2%) |
| `mean_score`          | Mean expression of 13 markers > 1.0 | 4,253 (13.1%)  |

**Threshold justification:** The threshold of 1.0 was inherited from the original script (Script 02) and is not independently optimized. A supplementary threshold sweep (0.5, 1.0, 1.5, 2.0) was performed (Section 3.4.1).

**Marker selection:** The 13 markers (*Krt8*, *Krt18*, *Krt7*, *Krt19*, *Sprr1a*, *Areg*, *Hbegf*, *Tnfrsf12a*, *Itgb6*, *Cldn18*, *Cldn4*, *Cryab*, *Cdkn1a*) include both general epithelial markers (e.g., *Krt7*, *Krt19*) and ADI-specific markers (e.g., *Sprr1a*). Because general epithelial markers are expressed in non-ADI epithelial cells, the `any_marker` strategy is expected to overestimate the population.

### 2.5 Resolution Sensitivity Analysis

Leiden clustering was run at seven resolutions: 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5.

**Reference set definition:** The reference set was defined as the set of cells belonging to clusters enriched for Krt8⁺ ADI (>90% marker-defined Krt8⁺ ADI-like cells) at the reference resolution (0.17). At this resolution, only cluster 2 met the threshold, containing **3,851 cells** (11.8%).

**Interpretation caveat:** The cluster-based reference reduces direct dependence on individual cell-level marker labels during the overlap calculation. However, because reference and enriched clusters are selected using the same marker-based annotation criterion, the analysis remains partially dependent on the initial annotation strategy. Therefore, the observed Jaccard values should be interpreted as **cluster-overlap stability conditional on the chosen annotation definition**, rather than as fully annotation-independent biological stability.

**Neighbor graph details:** The neighbor graph was computed once using `sc.pp.neighbors` with `n_neighbors = 15`, `n_pcs = 30`, `transformer = "sklearn"`, and Euclidean distance. The sklearn backend was explicitly selected for this analysis (not the Scanpy default, which is `None` and data-size-dependent). The resulting graph was held fixed across Leiden resolutions to isolate the effect of the resolution parameter. PCA was performed before graph construction (`n_comps = 30`, `svd_solver = "arpack"`). Leiden clustering was run with `flavor = "igraph"`, `n_iterations = 2`, and `directed = False`.

**Best cluster selection:** The best-enriched cluster was selected based on the **highest marker-defined ADI-like fraction** (not based on Jaccard similarity), ensuring that the Jaccard index was not used both for cluster selection and evaluation. The best-enriched cluster was selected independently of the Jaccard score, but its selection remained conditional on the marker-based annotation labels used to calculate the enrichment fraction.

For each resolution, two metrics were computed:

- **Jaccard(enriched):** Similarity between the reference set and all enriched clusters at that resolution.
- **Jaccard(best):** Similarity between the reference set and the single cluster with the highest marker-defined ADI-like fraction.

### 2.6 Statistical Analysis

- **Jaccard similarity index** for set overlap between cell populations.
- **Relative abundance** of marker-defined Krt8⁺ ADI-like cells per resolution.
- **Visualization:** stability curves with Jaccard(best) and Jaccard(enriched) across resolutions.

### 2.7 Supplementary Analyses

Six supplementary analyses were performed:

1. **Threshold sweep:** The three annotation strategies were applied at thresholds 0.5, 1.0, 1.5, and 2.0.
2. **Sprr1a-only:** Annotation using *Sprr1a* alone (>1.0), followed by the same resolution sensitivity analysis. Because *Sprr1a*⁺ cells represent only 3.86% of all cells, an enrichment threshold of 10% was used (instead of 90%). **The reference set in this analysis was defined as the same cluster 2 at resolution 0.17 (n = 3,851 cells) used in the 13-marker analysis; the *Sprr1a* > 1.0 mask was used only to identify enriched clusters at each resolution, not to filter the reference cells.**
3. **Seed stability:** Leiden clustering at resolution 0.17 was run with five random seeds (0–4). For each seed, the enriched cluster (>90% marker-defined ADI-like cells) was identified independently, and the Jaccard index was computed between the cell sets of these seed-specific enriched clusters. The neighbor graph was held fixed across seeds; only the clustering random state was varied. **Seed stability was assessed only for Leiden clustering on a fixed PCA representation and neighbor graph; it does not evaluate variability arising from PCA, neighbor-graph construction, or alternative graph parameters.**
4. **Marker expression profiling:** Mean expression, median expression, and percentage of positive cells were computed for *Krt8*, *Krt18*, and *Sprr1a* across three groups: reference cluster, best-enriched cluster, and other cells.
5. **Sample contribution analysis:** The contribution of each sample to the reference cluster and to the best-enriched cluster at each resolution was computed.
6. **Within-sample fraction analysis:** The fraction of cells from each sample that were assigned to the reference cluster was computed. Samples with fewer than 100 cells (only D28-E, n = 48) were flagged as low-cell samples. **The complete sample-level results for all 31 sample-level libraries (as represented in the GEO dataset) are provided in Supplementary Table S1 (`within_sample_fraction.csv`).**

### 2.8 Reproducibility

For the primary analysis, `random_state=0` was used. Seed sensitivity was separately evaluated using five random states (0–4) at resolution 0.17. The environment specification is provided in `requirements.txt`; this file lists package versions for Python, Scanpy, SciPy, anndata, igraph, and leidenalg, but is not a fully resolved lockfile.

---

## 3. Results

### 3.1 Aim 1: Adaptation and Assessment of the Published Computational Workflow on an Independent Dataset

**The publicly available computational workflow was adapted to the independent GSE141259 dataset. Because this dataset does not contain EGFP-based labels, the annotation component was implemented using marker gene expression rather than the original EGFP-based strategy.**

The normalized AnnData object was successfully generated:

| Metric                  | Value            |
| ----------------------- | ---------------- |
| Shape                   | (32,559, 18,952) |
| Cells                   | 32,559           |
| Genes (after filtering) | 18,952           |
| GFP_Status              | All "Unknown"    |
| Krt8+ADI-like           | 27,159 (83.4%)   |

**Table 1: Summary of workflow adaptation outcomes**

| Step              | Output                                          | Status    |
| ----------------- | ----------------------------------------------- | --------- |
| Normalization     | `adata_tulane_normalized.h5ad` (59.8 MB)        | ✅ Success |
| Annotation        | `adata_tulane_normalized_labeled.h5ad` (~60 MB) | ✅ Success |
| Leiden clustering | `adata_with_leiden_res017.h5ad` (74.4 MB)       | ✅ Success |

**Limitation:** Full reproduction including EGFP was not possible due to the absence of EGFP in GSE141259. The workflow was adapted to marker-based annotation rather than EGFP-based annotation.

### 3.2 Aim 2: Resolution Sensitivity Analysis

At the reference resolution (0.17), only one cluster (cluster 2) met the >90% enrichment threshold, containing **3,851 cells**.

**Table 2: Resolution sensitivity analysis results**

| Resolution | Clusters | Enriched clusters | Enriched cells | Jaccard(enriched) | Best cluster ID | Marker-defined ADI-like fraction | Best cluster cells | Jaccard(best) |
| ---------- | -------- | ----------------- | -------------- | ----------------- | --------------- | -------------------------------- | ------------------ | ------------- |
| 0.10       | 4        | 0                 | 0              | —                 | —               | —                                | —                  | —             |
| 0.15       | 5        | 1                 | 3,777          | **0.977**         | 2               | 0.990                            | 3,777              | **0.977**     |
| 0.20       | 6        | 1                 | 4,096          | **0.908**         | 3               | 0.990                            | 4,096              | **0.908**     |
| 0.25       | 6        | 1                 | 3,837          | **0.979**         | 3               | 0.988                            | 3,837              | **0.979**     |
| 0.30       | 6        | 1                 | 4,142          | **0.915**         | 5               | 0.988                            | 4,142              | **0.915**     |
| 0.40       | 8        | 3                 | 9,735          | **0.392**         | 6               | 0.988                            | 4,177              | **0.900**     |
| 0.50       | 11       | 5                 | 9,287          | **0.412**         | 6               | 0.988                            | 4,152              | **0.912**     |

**Figure 1: Stability curve of Krt8⁺ ADI population across resolutions**

![Figure 1](outputs/final_figures/Fig1_main_sensitivity.png)

*Figure 1 legend: (A) Jaccard similarity between the cluster-based reference set (cluster 2 at resolution 0.17, n = 3,851 cells) and (i) the best-enriched cluster (circles) and (ii) all enriched clusters (squares) across Leiden resolutions 0.1–0.5. (B) Number of Leiden clusters as a function of resolution.*

**Key findings:**

1. **High-overlap core:** The best-enriched cluster maintained Jaccard > 0.90 with the reference at resolutions 0.15–0.5.

2. **Resolution-sensitive cluster composition beyond the high-overlap core:** At resolutions 0.4 and 0.5, the population split into multiple enriched clusters (3 and 5). While the best-enriched cluster maintained high overlap (Jaccard > 0.90), the combined set of all enriched clusters showed lower overlap (Jaccard 0.39–0.41). This indicates resolution-sensitive cluster composition beyond the high-overlap core, rather than proving the existence of a biological "periphery."

3. **No enriched clusters at resolution 0.1:** At resolution 0.1, no cluster met the >90% enrichment threshold.

4. **High marker-defined ADI-like fraction in best cluster (98.8–99.0%):** The best-enriched cluster consistently contained >98% marker-defined Krt8⁺ ADI-like cells.

### 3.3 Aim 3: Annotation Strategy Comparison

**Table 3: Summary of annotation strategies**

| Strategy              | Positive cells | Percentage | Interpretation  |
| --------------------- | -------------- | ---------- | --------------- |
| `any_marker`          | 27,159         | 83.4%      | Very permissive |
| `two_or_more_markers` | 18,936         | 58.2%      | Stricter        |
| `mean_score`          | 4,253          | 13.1%      | Very strict     |

**Table 4: Pairwise Jaccard similarity between annotation strategies**

| Comparison       | Jaccard | Intersection | Union  |
| ---------------- | ------- | ------------ | ------ |
| `any` vs `two+`  | 0.697   | 18,936       | 27,159 |
| `any` vs `mean`  | 0.157   | 4,253        | 27,159 |
| `two+` vs `mean` | 0.225   | 4,253        | 18,936 |

**The observed positive-cell sets were nested:** all cells classified as positive by the `mean_score` strategy were also positive under the `two_or_more_markers` strategy, and all cells positive under the `two_or_more_markers` strategy were included in the `any_marker` set. This indicates that the differences in population size primarily reflect increasing stringency of the positivity criterion, rather than three entirely different cell sets.

**Figure 2: Jaccard overlap heatmap between annotation strategies**

![Figure 2](outputs/final_figures/Fig2_annotation_comparison.png)

*Figure 2 legend: (A) Pairwise Jaccard similarity matrix for the three annotation strategies. (B) Fraction of positive cells per strategy.*

**Table 5: Annotation discordance analysis**

| Category                                 | Count  | Percentage |
| ---------------------------------------- | ------ | ---------- |
| Positive in all three strategies         | 4,253  | 13.1%      |
| Negative in all three strategies         | 5,400  | 16.6%      |
| Discordant (at least one method differs) | 22,906 | **70.3%**  |

**Key finding:** 70.3% of cells showed annotation discordance across at least one of the three classification strategies. **Because the positive-cell sets were nested, the observed discordance primarily reflects differences in classification stringency rather than disagreement among three independent annotation systems.**

### 3.4 Supplementary Analyses

#### 3.4.1 Threshold Sweep

**Table 6: Threshold sweep results**

| Threshold | any   | two   | mean  |
| --------- | ----- | ----- | ----- |
| 0.5       | 83.4% | 58.3% | 35.0% |
| 1.0       | 83.4% | 58.2% | 13.1% |
| 1.5       | 82.2% | 56.2% | 5.6%  |
| 2.0       | 75.4% | 46.8% | 1.8%  |

**Figure 3: Supplementary analyses**

![Figure 3](outputs/final_figures/Fig3_supplementary.png)

*Figure 3 legend: (A) Threshold sweep curve for the three annotation strategies. (B) Sprr1a-only resolution sensitivity. (C) Seed stability heatmap (resolution 0.17).*

**Key findings:**

> The `any_marker` strategy remained **relatively permissive** across the tested thresholds, with the positive fraction decreasing from 83.4% at threshold 0.5–1.0 to 75.4% at threshold 2.0. This suggests that the strategy is **less threshold-sensitive than the `mean_score` approach**, although it still produces a large positive population. Because this strategy includes general epithelial markers (e.g., *Krt7*, *Krt19*), it is not a suitable criterion for specific estimation of the ADI population.

#### 3.4.2 Sprr1a-Only Analysis

Only **1,258 cells (3.86%)** had *Sprr1a* > 1.0. At the reference resolution, cluster 2 was the only cluster with >10% *Sprr1a*⁺ cells (20.9% enrichment), containing 3,851 cells.

**The reference set in this analysis was defined as the same cluster 2 at resolution 0.17 (n = 3,851 cells) used in the 13-marker analysis.** The *Sprr1a* > 1.0 mask was used only to identify enriched clusters at each resolution, not to filter the reference cells. Because the reference set was identical in both analyses, the Jaccard values are necessarily identical; **this does not constitute independent evidence that *Sprr1a* alone identifies the same population.** The overlap reflects the shared cluster-selection and reference-definition procedure, not marker equivalence.

**Table 7: Sprr1a-only resolution sensitivity**

| Resolution | J(best) | J(enriched) | Number of Sprr1a-enriched clusters | Sprr1a-enriched cluster IDs |
| ---------- | ------- | ----------- | ---------------------------------- | --------------------------- |
| 0.15       | 0.977   | 0.977       | 1                                  | [2]                         |
| 0.20       | 0.908   | 0.908       | 1                                  | [3]                         |
| 0.25       | 0.979   | 0.979       | 1                                  | [3]                         |
| 0.30       | 0.915   | 0.915       | 1                                  | [5]                         |
| 0.40       | 0.900   | 0.900       | 1                                  | [6]                         |
| 0.50       | 0.912   | 0.912       | 1                                  | [6]                         |

**At resolutions 0.4 and 0.5, the *Sprr1a*-enriched set consisted of the same single cluster identified as the best-enriched cluster; therefore, Jaccard(enriched) and Jaccard(best) were identical at these resolutions.** This is a consequence of the 10% enrichment threshold selecting only one cluster at these resolutions, not independent evidence of marker equivalence.

**Key findings:**

> The *Sprr1a*-only analysis showed high cluster-level overlap with the core identified by the 13-marker approach across the examined resolutions. This suggests that *Sprr1a* expression is concentrated in the same cluster-defined core. However, because the reference set was identical in both analyses and the enrichment criteria differed, the results should be interpreted as **supportive evidence of cluster-level overlap with the reference set** rather than as proof of marker specificity or biological equivalence.

#### 3.4.3 Seed Stability

**Table 8: Pairwise Jaccard between seeds (resolution 0.17)**

| Seed A | Seed B | Jaccard |
| ------ | ------ | ------- |
| 0      | 1      | 0.899   |
| 0      | 2      | 0.896   |
| 0      | 3      | 0.955   |
| 0      | 4      | 0.876   |
| 1      | 2      | 0.877   |
| 1      | 3      | 0.916   |
| 1      | 4      | 0.858   |
| 2      | 3      | 0.912   |
| 2      | 4      | 0.948   |
| 3      | 4      | 0.890   |

**Summary statistics:**

| Metric                         | Value     |
| ------------------------------ | --------- |
| Mean pairwise Jaccard          | **0.903** |
| Minimum Jaccard                | 0.858     |
| Maximum Jaccard                | 0.955     |
| Number of clusters (all seeds) | 5         |

**Key finding:**

> The enriched cluster showed high pairwise overlap across five random seeds (mean Jaccard = 0.903; range = 0.858–0.955), supporting **relative robustness to the tested random initializations**. Nevertheless, some variability remained, and the analysis does not exclude sensitivity to other algorithmic settings or graph-construction choices.

#### 3.4.4 Marker Expression Profiling

**Table 9: Marker expression at resolution 0.15**

| Group                   | Marker | Mean | Median | % > 1.0 | % > 2.0 |
| ----------------------- | ------ | ---- | ------ | ------- | ------- |
| Reference cluster       | Krt8   | 1.65 | 2.08   | 60.5%   | 52.1%   |
| Reference cluster       | Krt18  | 2.17 | 2.63   | 71.8%   | 67.4%   |
| Reference cluster       | Sprr1a | 0.63 | 0.00   | 20.9%   | 16.8%   |
| Best cluster (res=0.15) | Krt8   | 1.67 | 2.10   | 61.1%   | 52.6%   |
| Best cluster (res=0.15) | Krt18  | 2.19 | 2.65   | 72.5%   | 68.0%   |
| Best cluster (res=0.15) | Sprr1a | 0.64 | 0.00   | 21.1%   | 16.9%   |
| Other cells             | Krt8   | 0.69 | 0.00   | 29.2%   | 21.6%   |
| Other cells             | Krt18  | 0.70 | 0.00   | 29.2%   | 22.8%   |
| Other cells             | Sprr1a | 0.04 | 0.00   | 1.6%    | 1.0%    |

**Figure 4: Marker expression across cell groups**

![Figure 4](outputs/final_figures/Fig4_marker_expression.png)

*Figure 4 legend: Mean expression of Krt8, Krt18, and Sprr1a across three groups (reference cluster, best cluster at resolution 0.15, and other cells). Percentages indicate the fraction of cells with expression >1.0.*

**Key findings:**

1. *Krt8* and *Krt18* expression was higher in the reference cluster than in other cells, supporting their enrichment in the high-overlap core. However, their expression in a substantial fraction of other cells (29.2% positive for both) indicates that neither marker alone provides a fully specific classification.

2. *Sprr1a* positivity was substantially enriched in the reference cluster (20.9%) compared with other cells (1.6%). Nevertheless, most reference-cluster cells did not exceed the selected *Sprr1a* positivity threshold.

3. The expression profiles support marker enrichment within the reference cluster, but do not independently establish its biological identity or demonstrate that *Sprr1a* specifically labels the entire ADI population.

4. The near-identical expression profiles of the reference cluster and the best-enriched cluster at resolution 0.15 are consistent with their high Jaccard overlap. However, because these groups overlap substantially, **this comparison should not be considered independent biological validation**.

#### 3.4.5 Sample Contribution and Within-Sample Fraction Analysis

**Table 10: Sample contribution and within-sample fraction**

| Sample ID | Total cells | Reference cells | Contribution to reference (%) | Reference fraction within sample (%) | Note                          |
| --------- | ----------- | --------------- | ----------------------------- | ------------------------------------ | ----------------------------- |
| D21-E     | 2,088       | 243             | 6.3%                          | 11.6%                                |                               |
| D13-E1    | 1,133       | 231             | 6.0%                          | 20.4%                                |                               |
| D12-E1    | 1,067       | 199             | 5.2%                          | 18.7%                                |                               |
| D7-E1     | 728         | 180             | 4.7%                          | 24.7%                                |                               |
| D9-E1     | 685         | 175             | 4.5%                          | 25.5%                                |                               |
| D13-E2    | 913         | 174             | 4.5%                          | 19.1%                                |                               |
| D11-E1    | 805         | 172             | 4.5%                          | 21.4%                                |                               |
| D5-E1     | 1,248       | 163             | 4.2%                          | 13.1%                                |                               |
| D11-E2    | 972         | 151             | 3.9%                          | 15.5%                                |                               |
| D9-E2     | 860         | 151             | 3.9%                          | 17.6%                                |                               |
| NC-E1     | 1,042       | 13              | 0.3%                          | 1.2%                                 |                               |
| NC-E2     | 1,334       | 6               | 0.2%                          | 0.4%                                 |                               |
| D28-E     | 48          | 6               | 0.2%                          | 12.5%                                | **Low-cell sample (n < 100)** |

*Selected samples are shown for presentation purposes. The complete sample-level results for all 31 sample-level libraries are provided in Supplementary Table S1 (`within_sample_fraction.csv`).*

**Figure 5: Sample contribution to the reference cluster**

![Figure 5](outputs/final_figures/Fig5_sample_contribution.png)

*Figure 5 legend: (A) Contribution of each sample to the reference cluster. Blue bars indicate injured samples (D-series); red bars indicate control samples (NC-series). (B) Comparison of sample contribution between the reference cluster and the best-enriched cluster at resolution 0.15.*

**Table 11: Pooled within-condition reference-cluster fractions**

| Condition    | Total cells | Reference cells | Pooled reference fraction (%) |
| ------------ | ----------- | --------------- | ----------------------------- |
| Control (NC) | 2,376       | 19              | **0.8%**                      |
| Injured (D)  | 30,183      | 3,832           | **12.7%**                     |

*Fractions were calculated by dividing the total number of reference-cluster cells by the total number of analyzed cells within each condition. These are pooled descriptive estimates and should not be interpreted as the mean of sample-level fractions.*

**Key findings:**

1. **The reference cluster includes cells from multiple samples**, with no single sample contributing more than 6.3% of the total reference population. This argues against domination of the reference set by a single sample. This describes sample contribution to the pooled reference set and should not be confused with within-sample prevalence.

2. **Pooled within-condition reference-cluster fractions were higher in injured samples (12.7%) than in controls (0.8%)**, although substantial heterogeneity was observed across injured samples (range: 2.8%–25.5%).

3. **D28-E (n = 48 cells) was flagged as a low-cell sample**; its within-sample fraction (12.5%) should be interpreted with caution due to the small denominator.

4. **The near-identical sample composition of the best-enriched cluster and the reference cluster** at each resolution is consistent with the high Jaccard values.

**Interpretation:**

> The reference cluster is not dominated by a single sample (maximum contribution: 6.3%). Pooled within-condition reference-cluster fractions were higher in the injured samples overall than in the two control samples (12.7% vs. 0.8%), consistent with an injury-associated pattern. However, the within-sample fraction varies considerably across injured samples (2.8%–25.5%), indicating that the response to injury is heterogeneous. These results are descriptive; **because cells are not independent biological replicates, formal statistical comparisons should account for the biological replicate structure of the study. Sample-level analysis should be performed using the appropriate experimental unit, as defined by the original study design.** With only two control samples, statistical power is limited.

---

## 4. Discussion

### 4.1 Principal Methodological Finding

The results support a **methodological** conclusion:

> **The marker-defined Krt8⁺ ADI-like population contains a high-overlap core that persists across clustering resolutions (Jaccard > 0.90 for the best-enriched cluster). Beyond this core, cluster composition is resolution-sensitive (Jaccard drops to 0.39–0.41 for all enriched clusters combined at resolutions ≥0.4). Annotation strategy strongly affects population size (83.4% → 13.1%), and 70.3% of cells showed annotation discordance across at least one method.**

**Operational definition:** In this report, the term **"stable core"** refers operationally to the high-overlap cell set identified by cluster-based comparisons across Leiden resolutions. It does not, by itself, establish a discrete or independently validated biological cell population.

**Interpretation caveat:** Because the reference set and enriched clusters are selected using the same marker-based annotation criterion, the Jaccard values should be interpreted as **cluster-overlap stability conditional on the chosen annotation definition**, not as annotation-independent biological stability.

### 4.2 Biological Interpretation: A Hypothesis, Not a Conclusion

The observed sensitivity *may* reflect a continuous spectrum of transitional cell states, but this remains a hypothesis. The present analysis provides methodological evidence (sensitivity to thresholds and resolutions), not biological evidence.

The high Jaccard values for the best-enriched cluster indicate cluster-overlap stability, but do not by themselves establish that this cluster represents a biologically distinct population. To strengthen this interpretation, future analyses should examine: (i) marker expression **across all tested resolutions**, rather than only in the reference cluster and the best-enriched cluster at resolution 0.15 (Section 3.4.4); (ii) differential expression between the high-overlap core and cells outside it; and (iii) **time-resolved and condition-level comparisons** of within-sample fractions. In particular, *Sprr1a* expression should be examined separately, because positivity for any of the 13 markers is not equivalent to specific identification of Krt8⁺ ADI cells.

### 4.3 What This Study Does and Does Not Show

| This study shows                                             | This study does NOT show                                     |
| ------------------------------------------------------------ | ------------------------------------------------------------ |
| A high-overlap core of **marker-defined Krt8⁺ ADI-like** cells persists across the tested resolutions (Jaccard > 0.9) | That Krt8⁺ ADI cells are biologically a continuous spectrum  |
| Cluster composition beyond the high-overlap core is resolution-sensitive | That the population is an artifact                           |
| Annotation strategy strongly affects population size (83% → 13%) | That the original study's conclusions are invalid            |
| 70.3% of cells show annotation discordance                   | That EGFP-based labeling would give the same results         |
| Leiden clustering shows relative robustness across five seeds (mean Jaccard = 0.903) | That the high-overlap core is transcriptionally distinct from other cells |
| *Sprr1a* expression is enriched in the core (20.9% vs. 1.6%) | That *Sprr1a* alone is a specific and reliable marker for the entire ADI population |
| The reference cluster is not dominated by a single sample (maximum 6.3%) | That the core is functionally homogeneous                    |
| Pooled within-condition reference-cluster fractions are higher in injured samples overall (12.7%) than controls (0.8%) | That all Krt8⁺ ADI cells are injury-induced, or that the difference is statistically significant |

### 4.4 Limitations

1. **Absence of EGFP:** GSE141259 lacks the EGFP transgene.
2. **Threshold choice:** `THRESH = 1.0` is an arbitrary choice.
3. **Dataset context:** GSE141259 is an independent longitudinal bleomycin-injury dataset with a high-resolution epithelial-cell component. Although it provides relevant biological context for evaluating injury-associated epithelial states, it is not the same dataset as the EGFP-labeled scRNA-seq data generated in the Peng et al. study.
4. **Single dataset:** Results are based on one dataset.
5. **Reference set dependency:** The reference set is defined using the same marker-based annotation, so Jaccard values are conditional on this definition.
6. ***Sprr1a*-only enrichment threshold:** The *Sprr1a*-only analysis used a 10% enrichment threshold (instead of 90%) because *Sprr1a*⁺ cells represent only 3.86% of all cells. The reference set was identical to that of the 13-marker analysis; therefore, the identical Jaccard values are a consequence of the shared reference definition, not independent evidence of marker equivalence. **Moreover, because the *Sprr1a*-based enrichment criterion selected a different set of clusters at some resolutions, the Jaccard(enriched) values are not directly comparable between the two analyses.**
7. **Seed stability scope:** Five seeds provide evidence of relative robustness, but do not exclude sensitivity to other algorithmic settings. **Seed stability was assessed only for Leiden clustering on a fixed PCA representation and neighbor graph; it does not evaluate variability arising from PCA, neighbor-graph construction, or alternative graph parameters.**
8. **Sample-level inference:** The within-sample fraction comparison is descriptive. **Because cells are not independent biological replicates, formal statistical comparisons should account for the biological replicate structure of the study. Sample-level analysis should be performed using the appropriate experimental unit, as defined by the original study design.** With only two control samples, statistical power is limited.
9. **Low-cell sample:** D28-E (n = 48) was flagged; its within-sample fraction should be interpreted with caution.
10. **Pooled vs. sample-level fractions:** The 12.7% vs. 0.8% comparison is a pooled fraction, not a mean of sample-level fractions. Sample-level averages may differ.
11. **Sample-level libraries:** The "31 samples" refers to sample-level libraries as represented in the GEO dataset; this is not necessarily equivalent to 31 independent biological replicates.

### 4.5 Link to Course Principles

This project directly applies the principle **"Challenge Your Findings Before Claiming Discovery"** (Slide 4 of the course). The parallel with Bagherlou et al. (2026) is **methodological**: both studies show that findings can be sensitive to analytical choices, but they address different biological questions.

### 4.6 Summary Schematic

**Figure 6: Summary of findings**

![Figure 6](outputs/final_figures/Fig6_summary_schematic.png)

*Figure 6 legend: Conceptual summary of the main findings. (Left) Jaccard stability refers to cluster overlap: the high-overlap core persists (Jaccard > 0.9) while cluster composition beyond the core is resolution-sensitive (Jaccard < 0.5 at high resolution). (Middle) Annotation sensitivity refers to cell definition: population size ranges from 83% to 13% depending on annotation strategy. (Right) The injured/control difference is a descriptive pattern in the present data (pooled within-condition fractions: 12.7% vs. 0.8%), not proof of a causal relationship.*

### 4.7 Implications for Future Studies

1. **Documentation:** Future studies should explicitly report the resolution and annotation threshold used.
2. **Sensitivity analysis:** We recommend that scRNA-seq studies targeting rare populations include a sensitivity analysis as a standard supplementary analysis.
3. **Biological interpretation:** The marker-defined Krt8⁺ ADI-like population should be interpreted as having a high-overlap core and resolution-sensitive cluster composition beyond it.
4. **Marker specificity:** *Sprr1a* expression is enriched in the core, but this does not establish it as a specific marker for the entire ADI population.
5. **Sample-level analysis:** Compare within-sample fractions across injury time points (early vs. late) using sample-level summaries (e.g., dot plot of per-sample fractions) rather than cell-level tests.
6. **Functional validation (future directions):** Trajectory analysis, RNA velocity, or differential expression between the core and other cells could provide additional evidence for the biological identity of the core. These approaches are proposed as further investigation paths, not as methods that alone establish the biological identity of ADI cells.

---

## 5. Conclusion

**The marker-defined Krt8⁺ ADI-like population contains a high-overlap computational core across the tested Leiden resolutions. However, the estimated population size is strongly dependent on the annotation strategy, while cluster composition beyond the high-overlap core is resolution-sensitive.**

Additional conclusions:

1. **The marker-defined Krt8⁺ ADI-like population contains a high-overlap core** that persists across the tested Leiden resolutions (Jaccard > 0.90 for the best-enriched cluster).
2. **Cluster composition beyond the high-overlap core is resolution-sensitive** (Jaccard drops to 0.39–0.41 at resolutions ≥0.4).
3. **Population definition is highly sensitive to annotation strategy:** from 83.4% to 13.1%, with nested positive-cell sets (`mean_score` ⊂ `two_or_more_markers` ⊂ `any_marker`).
4. **70.3% of cells showed annotation discordance** across at least one classification strategy; this primarily reflects differences in classification stringency.
5. **Leiden clustering shows relative robustness** across five seeds (mean Jaccard = 0.903; range 0.858–0.955).
6. ***Sprr1a* expression is enriched in the high-overlap core** (20.9% positive vs. 1.6% in other cells), although most core cells do not exceed the *Sprr1a* threshold.
7. **The reference cluster includes cells from multiple samples**, with no single sample contributing more than 6.3% of the total reference population. Pooled within-condition reference-cluster fractions were higher in the injured samples overall than in the two control samples (12.7% vs. 0.8%), although substantial heterogeneity was observed across injured samples (range: 2.8%–25.5%).
8. **Recommendation:** Future studies should document their annotation threshold and report sensitivity to this choice.

---

## 6. Outputs and Files

### 6.1 Data Files

| File                                            | Path                          | Size    |
| ----------------------------------------------- | ----------------------------- | ------- |
| `adata_tulane_normalized.h5ad`                  | `data/processed/`             | 59.8 MB |
| `adata_tulane_normalized_labeled.h5ad`          | `data/processed/`             | ~60 MB  |
| `adata_with_leiden_res017_20261206_044726.h5ad` | `outputs/umap_leiden_res017/` | 74.4 MB |

### 6.2 Sensitivity Analysis Outputs

| File                          | Path                                               |
| ----------------------------- | -------------------------------------------------- |
| `sensitivity_v2_summary.csv`  | `outputs/sensitivity_analysis_v2/20261206_051534/` |
| `stability_curve_v2.png`      | same                                               |
| `sensitivity_v2_summary.json` | same                                               |

### 6.3 Annotation Comparison Outputs

| File                              | Path                                             |
| --------------------------------- | ------------------------------------------------ |
| `annotation_strategy_summary.csv` | `outputs/annotation_comparison/20261206_045837/` |
| `pairwise_jaccard.csv`            | same                                             |
| `jaccard_heatmap.png`             | same                                             |
| `ambiguous_cells_summary.csv`     | same                                             |

### 6.4 Supplementary Analysis Outputs

| Analysis               | Path                                              |
| ---------------------- | ------------------------------------------------- |
| Threshold sweep        | `outputs/threshold_sweep/20261206_052522/`        |
| Sprr1a-only            | `outputs/sprr1a_only/20261206_052828/`            |
| Seed stability         | `outputs/seed_stability/20261206_052629/`         |
| Marker expression      | `outputs/marker_expression/20261206_053356/`      |
| Sample contribution    | `outputs/sample_contribution/20261206_053607/`    |
| Within-sample fraction | `outputs/within_sample_fraction/20261206_054229/` |

### 6.5 Final Figures

| Figure   | File                                                   |
| -------- | ------------------------------------------------------ |
| Figure 1 | `outputs/final_figures/Fig1_main_sensitivity.png`      |
| Figure 2 | `outputs/final_figures/Fig2_annotation_comparison.png` |
| Figure 3 | `outputs/final_figures/Fig3_supplementary.png`         |
| Figure 4 | `outputs/final_figures/Fig4_marker_expression.png`     |
| Figure 5 | `outputs/final_figures/Fig5_sample_contribution.png`   |
| Figure 6 | `outputs/final_figures/Fig6_summary_schematic.png`     |

### 6.6 Scripts

| Script                          | Purpose                                                      |
| ------------------------------- | ------------------------------------------------------------ |
| `01_build_tulane_normalized.py` | Data normalization (modified)                                |
| `02_label_krt8_adi_like.py`     | Krt8⁺ ADI annotation                                         |
| `03_leiden_umap_and_plots.py`   | Leiden clustering + UMAP (modified)                          |
| `05_sensitivity_analysis_v2.py` | Resolution sensitivity analysis with cluster-based reference |
| `06_annotation_comparison.py`   | Annotation strategy comparison                               |
| `07_threshold_sweep.py`         | Threshold sweep (supplementary)                              |
| `08_sprr1a_only.py`             | Sprr1a-only analysis (supplementary)                         |
| `09_seed_stability.py`          | Seed stability (supplementary)                               |
| `10_marker_expression.py`       | Marker expression profiling (supplementary)                  |
| `11_sample_contribution.py`     | Sample contribution analysis (supplementary)                 |
| `13_within_sample_fraction.py`  | Within-sample fraction analysis (supplementary)              |
| `12_make_figures.py`            | Final report figures                                         |
| `run_fast.py`                   | Parallel execution wrapper (10 cores)                        |

---

## 7. Recommendations for Next Steps

1. **If access to original data (GSE311198) is obtained:** Repeat the sensitivity analysis with EGFP.
2. **Differential expression:** Compare the high-overlap core vs. cells outside it to assess transcriptional distinctness.
3. **Trajectory analysis:** If the "continuous spectrum" hypothesis is to be tested, apply Monocle3 or Slingshot.
4. **RNA velocity:** Assess directional transitions between AT2, Krt8⁺ ADI, and AT1 states.
5. **Time-resolved analysis:** Compare within-sample fractions across different injury time points (early vs. late) at the sample level.
6. **Dissemination:** With your approval, this analysis could be developed into a methodological note or supplementary analysis for a future group publication.

---

## 8. References

1. Peng F, Jiang C, Zheng Z, Aliyari S, Shan D, Sabharwal A, Yin Q, Saito S, et al. Transcriptomic signature-guided depletion of intermediate alveolar epithelial cells ameliorates pulmonary fibrosis in mice. *Nature Communications*. 2026;17:1636. DOI: 10.1038/s41467-026-68354-y

2. Bagherlou N, Aliyari S, Salehi Z, Pirouzkhah M, Weis CA. Recurrent microRNA–gene associations with tumour cytolytic activity and their sensitivity to immune composition. *Cancer Immunology, Immunotherapy*. 2026. DOI: 10.1007/s00262-026-04629-z

3. Kiselev VY, Andrews TS, Hemberg M. Challenges in unsupervised clustering of single-cell RNA-seq data. *Nature Reviews Genetics*. 2019;20(5):273–282.

4. Freytag S, Tian L, Lönnstedt I, Ng M, Bahlo M. Comparison of clustering tools in R for medium-sized 10x Genomics single-cell RNA-sequencing data. *F1000Research*. 2018;7:1297.

5. GitHub repository: `Shahram-Bioinfo/scRNAseq-egfp-krt8-adi` — Analysis code for Peng et al. (2026).

6. GEO accession [GSE141259](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141259) — Longitudinal single-cell RNA sequencing of mouse lung after bleomycin injury.

7. GEO accession [GSE311198](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311198) — EGFP-labeled scRNA-seq data from Peng et al. (2026).

8. Course materials: *From Data to Proposal — A Scientific Framework for Research Ideation, Critical Evaluation, and Grant Development*. Short Course, 2026.

---

## 9. Appendix: Reproduction Commands

```powershell
# 1. Activate environment
conda activate krt8-sensitivity

# 2. Navigate to scripts directory
Set-Location "E:\Bioinformatics_Course\02_Grant_Ideation\Krt8_ADI_Sensitivity\code\scRNAseq-egfp-krt8-adi\scripts"

# 3. Run normalization
python 01_build_tulane_normalized.py

# 4. Annotate Krt8+ADI-like cells
python 02_label_krt8_adi_like.py

# 5. Leiden clustering + UMAP (via parallel wrapper)
python run_fast.py

# 6. Resolution sensitivity analysis
python 05_sensitivity_analysis_v2.py

# 7. Annotation strategy comparison
python 06_annotation_comparison.py

# 8. Supplementary analyses
python 07_threshold_sweep.py
python 08_sprr1a_only.py
python 09_seed_stability.py
python 10_marker_expression.py
python 11_sample_contribution.py
python 13_within_sample_fraction.py

# 9. Generate final report figures
python 12_make_figures.py
```

---

**Acknowledgments:** I thank Dr. Shahram Aliyari for the course *From Data to Proposal*, which provided the conceptual framework for this project. I also acknowledge the open-source community behind Scanpy, SciPy, and Matplotlib.

**Conflict of Interest:** None declared.

**Data Availability:** The original analysis code is available in the public GitHub repository `Shahram-Bioinfo/scRNAseq-egfp-krt8-adi`. The additional scripts developed for this project (Scripts 05–13) are currently available upon request and are intended for public deposition following review and approval. The repository and commit identifier will be specified in the final publicly archived version.

---

*Report prepared December 2026*