# Methodological note: limitations and interpretation

*This document accompanies the sensitivity analysis of the Krt8⁺ ADI-like
population in GSE141259. It is intended to support careful interpretation of
the repository and is consistent with the project report.*

---

## 1. Absence of EGFP labels

The GSE141259 dataset does not contain the EGFP transgene used in the original
study (Peng et al., 2026). Annotation in this repository is therefore based on
marker gene expression, not EGFP-based labeling.

## 2. Reference-set dependency

The cluster-based reference set and the enriched clusters are selected using
the same marker-based annotation criterion. Jaccard values should therefore be
interpreted as *cluster-overlap stability conditional on the chosen annotation
definition*, not as annotation-independent biological stability.

## 3. Threshold choice

The expression threshold of 1.0 (log1p-normalized) was inherited from the
original script and is not independently optimized. A threshold sweep
(0.5, 1.0, 1.5, 2.0) is provided as a supplementary analysis.

## 4. Annotation strategies are nested

The three annotation strategies (`mean_score` ⊂ `two_or_more_markers` ⊂
`any_marker`) are nested sets. The observed discordance (70.3% of cells)
primarily reflects differences in classification stringency, not disagreement
among independent annotation systems.

## 5. Scope of seed stability

Seed stability was assessed only for Leiden clustering on a fixed PCA
representation and neighbor graph. It does not evaluate variability from PCA,
graph construction, or alternative graph parameters.

## 6. Descriptive sample-level comparisons

Within-condition pooled fractions (injured 12.7% vs. control 0.8%) are
descriptive. Cells are not independent biological replicates, and with only
two control samples statistical power is limited.

## 7. Single dataset

Results are based on one dataset (GSE141259) and should be validated in
independent data, including EGFP-labeled data (GSE311198) and human datasets.

## 8. Sprr1a-only analysis

The *Sprr1a*-only analysis used the same reference set as the 13-marker
analysis. The identical Jaccard values are a consequence of the shared
reference definition, not independent evidence of marker equivalence.

## 9. Low-cell sample

Sample D28-E (n = 48 cells) is flagged as a low-cell sample; its
within-sample fraction should be interpreted with caution.

## 10. What this analysis does and does not show

**It shows:**

- A high-overlap marker-defined core persists across the tested resolutions
  (Jaccard > 0.90 for the best-enriched cluster).
- Annotation strategy strongly affects estimated population size
  (83.4% → 58.2% → 13.1%).
- 70.3% of cells show annotation discordance across at least one strategy,
  primarily reflecting differences in classification stringency.
- Leiden clustering shows relative robustness across five seeds
  (mean Jaccard = 0.903; range 0.858–0.955).
- *Sprr1a* expression is enriched in the reference cluster (20.9% positive
  vs. 1.6% in other cells).
- The reference cluster includes cells from multiple samples, with no single
  sample contributing more than 6.3% of the total reference population.

**It does not show:**

- That Krt8⁺ ADI cells are biologically a continuous spectrum.
- That the population is an artifact.
- That EGFP-based labeling would give the same results.
- That the high-overlap core is transcriptionally distinct from other cells.
- That *Sprr1a* alone is a specific and reliable marker for the entire ADI
  population.
- That the core is functionally homogeneous.
- That all Krt8⁺ ADI cells are injury-induced, or that the injured/control
  difference is statistically significant.

---

*This note is consistent with the project report
(`doc/Sensitivity_Analysis_Krt8_ADI_Population_Stability.md`) and with
Issue #1 of this repository.*
