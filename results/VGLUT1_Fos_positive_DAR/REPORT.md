# Fos-positive VGLUT1 neuron differential accessibility report

## Scope and design

This analysis tests paired versus unpaired chromatin accessibility **within
Fos-positive VGLUT1 neurons** from BLA and piriform cortex (PC). It is not a
Fos-positive versus Fos-negative comparison.

- Fos-positive definition: project-standard metadata rule `IEG1 > 0`.
- The rule agrees with detectable RNA `Fos` counts for 98.9% of BLA cells and
  99.3% of PC cells.
- Acquisition contrast: `P_A - U_A`.
- Retrieval contrast: `P_R - U_R`.
- Positive log2 fold change indicates greater accessibility in the paired group.
- Counts were summed by biological-replicate library.
- Differential accessibility used an edgeR robust quasi-likelihood
  negative-binomial model with TMM normalization.
- Sparse-ATAC peak filter: `filterByExpr(min.count = 3,
  min.total.count = 10)`.
- Significance threshold: FDR < 0.05 and absolute log2FC >= 0.5.

## Fos-positive sample support

| Region | Group | Fos+ cells | Libraries contributing | Cells per library |
|---|---:|---:|---:|---|
| BLA | U_A | 4 | 2 of 3 | 0, 3, 1 |
| BLA | P_A | 16 | 3 of 3 | 6, 8, 2 |
| BLA | U_R | 17 | 3 of 3 | 3, 7, 7 |
| BLA | P_R | 55 | 3 of 3 | 1, 30, 24 |
| PC | U_A | 56 | 3 of 3 | 21, 12, 23 |
| PC | P_A | 84 | 3 of 3 | 34, 46, 4 |
| PC | U_R | 78 | 3 of 3 | 21, 3, 54 |
| PC | P_R | 66 | 3 of 3 | 24, 12, 30 |

The BLA acquisition comparison is particularly underpowered because one U_A
library contains no Fos-positive cells and the other two contain only four
cells in total.

## DAR results

| Region | Contrast | Libraries | Peaks tested | Significant DARs |
|---|---:|---:|---:|---:|
| BLA | Acquisition | 3 P_A vs 2 U_A | 540 | 0 |
| BLA | Retrieval | 3 P_R vs 3 U_R | 3,848 | 0 |
| PC | Acquisition | 3 P_A vs 3 U_A | 11,543 | 0 |
| PC | Retrieval | 3 P_R vs 3 U_R | 7,851 | 0 |

No peak passes the prespecified FDR threshold in any contrast.

## Exploratory nominal signals

These are the smallest raw P values and are **not statistically significant
after multiple-testing correction**.

| Region | Contrast | Nearest gene | log2FC | P value | FDR |
|---|---|---:|---:|---:|---:|
| BLA | Acquisition | Arhgap33 | 6.001 | 0.00997 | 0.744 |
| BLA | Retrieval | Ppp6r3 | 6.347 | 0.00101 | 0.998 |
| PC | Acquisition | Cacna1d | 4.430 | 0.0000673 | 0.409 |
| PC | Retrieval | Gan | 5.845 | 0.000870 | 1.000 |

Large fold changes in this subset often reflect peaks detected in only a few
Fos-positive cells or libraries. They should not be interpreted as supported
condition effects without additional Fos-positive nuclei or targeted
validation.

## Interpretation

The Fos-positive-only analysis provides no FDR-supported evidence for paired
versus unpaired differential accessibility. This is best interpreted as an
**inconclusive, low-power result**, especially in BLA, rather than evidence
that Fos-positive neurons lack accessibility changes. The piriform-cortex
subsets have better cell support but still show substantial library imbalance
and sparse peak detection.

Nearest-gene annotations are proximity-based and do not establish that a peak
regulates the named gene.

## Outputs

- `DAR_summary.tsv`: analysis-level counts and thresholds.
- `qc/`: per-library total VGLUT1 cells, Fos-positive cells, and Fos-positive
  ATAC counts.
- `tables/`: complete edgeR results for all four contrasts.
- `plots/`: individual and combined volcano plots in PNG and PDF formats.
- `analysis_manifest.rds` and `sessionInfo.txt`: reproducibility metadata.

![Fos-positive VGLUT1 DAR volcano plots](plots/VGLUT1_DAR_volcano_grid.png)

## Reproduce

```sh
Rscript scripts/run_vglut1_dar.R \
  BLA_VGLUT1.rds \
  PC_VGLUT1.rds \
  results/VGLUT1_Fos_positive_DAR \
  fos_positive
```
