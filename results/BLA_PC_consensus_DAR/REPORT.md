# BLA–PC consensus-peak differential accessibility report

## Executive findings

- The common recount produced 132475 directly comparable consensus peaks across
  all 24 region-by-animal libraries.
- The overall BLA–PC contrast identified 48713 peaks at FDR < 0.05; 42413 also
  exceeded the absolute log2FC threshold of 0.5. This broad separation is
  descriptive of region, neuronal-subtype composition, and any constant
  region-level processing effect; it should not be interpreted as a
  behavior-specific result.
- The acquisition region-by-pairing interaction identified two peaks at both
  FDR < 0.05 and absolute log2FC >= 0.5:
  `4-37133476-37134419` (log2FC = -3.019, FDR = 0.0205) and
  `16-2104363-2105272` (log2FC = -2.922, FDR = 0.0276). Both negative effects
  indicate that the BLA-minus-PC accessibility difference was larger in the
  unpaired than paired acquisition group.
- No retrieval region-by-pairing interaction peak passed FDR < 0.05.
- Interaction estimates use six matched animals per phase (three paired and
  three unpaired), so these two acquisition candidates require replication and
  locus-level validation.

## Analysis design

- 132475 non-overlapping consensus peaks constructed from the BLA and PC RDS assays.
- 83065 peaks supported by both input assays; 23220 BLA-only and 26190 PC-only candidates.
- 13552 VGLUT1 neurons across 24 libraries from 12 matched animals.
- Fragments were recounted against identical genomic intervals before testing.
- Peak counts were aggregated by biological-replicate library.
- Models used animal as a blocking factor, preserving the paired BLA–PC design.
- Significant DAR: FDR < 0.05 and absolute log2FC >= 0.5.

## Contrast summary

| contrast | n_samples | residual_df | n_peaks_tested | n_positive | n_negative | n_fdr_significant |
|---|---|---|---|---|---|---|
| overall | 24 | 11 | 109470 | 21952 | 20461 | 48713 |
| P_A |  6 |  2 |  98354 | 14478 | 12520 | 27214 |
| U_A |  6 |  2 |  45765 |  2996 |  1660 |  4665 |
| P_R |  6 |  2 | 106998 | 16798 | 15088 | 32250 |
| U_R |  6 |  2 |  49948 |  1912 |   850 |  2762 |
| acquisition_interaction | 12 |  4 |  90184 |     0 |     2 |     2 |
| retrieval_interaction | 12 |  4 | 108465 |     0 |     0 |     0 |

For region contrasts, positive log2FC means greater accessibility in BLA and
negative log2FC means greater accessibility in PC. Interaction log2FC measures
whether the paired-versus-unpaired BLA–PC difference changes between conditions.

## Overall BLA–PC leading peaks

| peak_id | nearest_gene | source | logFC | PValue | FDR |
|---|---|---|---|---|---|
| 1-194084209-194085147 | Pwwp2b | BLA_and_PC | 2.869 | 4.32e-50 | 4.73e-45 |
| 2-125871148-125872080 |  | BLA_only | 3.718 | 1.29e-49 | 7.04e-45 |
| 2-242290080-242290975 | St6galnac3 | BLA_only | 3.161 | 2.14e-48 | 7.81e-44 |
| 5-80167260-80168182 |  | BLA_only | 4.670 | 3.97e-48 | 1.09e-43 |
| 9-32517330-32518221 |  | BLA_only | 2.707 | 2.02e-45 | 4.42e-41 |

## Acquisition interaction leading peaks

| peak_id | nearest_gene | source | logFC | PValue | FDR |
|---|---|---|---|---|---|
| 4-37133476-37134419 |  | BLA_and_PC | -3.019 | 2.27e-07 | 2.05e-02 |
| 16-2104363-2105272 |  | BLA_and_PC | -2.922 | 6.12e-07 | 2.76e-02 |
| 2-49037535-49038403 | Emb | PC_only | -4.298 | 1.76e-06 | 5.29e-02 |
| 11-40506246-40507232 |  | BLA_and_PC | -2.963 | 3.37e-06 | 7.60e-02 |
| 13-13146592-13147518 |  | PC_only | -3.659 | 5.57e-06 | 7.97e-02 |

## Retrieval interaction leading peaks

| peak_id | nearest_gene | source | logFC | PValue | FDR |
|---|---|---|---|---|---|
| 1-96625670-96626473 |  | BLA_and_PC | 2.865 | 1.28e-06 | 1.01e-01 |
| 1-53260669-53261430 | LOC102546375 | BLA_and_PC | 2.248 | 2.44e-06 | 1.01e-01 |
| 5-135555310-135556157 |  | BLA_only | 4.328 | 3.59e-06 | 1.01e-01 |
| 3-123314047-123314962 |  | BLA_only | 4.046 | 5.80e-06 | 1.01e-01 |
| 1-53262837-53263388 | LOC102546375 | BLA_and_PC | 1.898 | 6.22e-06 | 1.01e-01 |

## Figures

![Pseudobulk MDS](plots/sample_MDS.png)

![Behavior-specific region contrasts](plots/behavior_specific_region_volcano_grid.png)

![Region-by-pairing interactions](plots/region_by_pairing_interaction_volcano_grid.png)

![Acquisition interaction peak differences](plots/acquisition_interaction_peak_differences.png)

## Interpretation boundary

The overall region contrast measures a large anatomical difference and may also
reflect differences in the composition of VGLUT1 neuronal subtypes. BLA and PC were
produced by separate Cell Ranger ARC aggregations, so a region-wide technical effect
cannot be distinguished from anatomy in the overall contrast. The interaction
contrasts are more directly relevant to region-specific conditioning responses and
are less sensitive to a constant region-wide batch effect. Peak-to-gene annotation
is proximity-based and does not prove regulation.

## Reproducibility

- Full peak-level results are in `tables/`.
- The common pseudobulk count matrix is in `matrix/`.
- Per-sample recount and MDS QC are in `qc/`.
- Model and package details are recorded in `analysis_manifest.rds` and
  `sessionInfo.txt`.
