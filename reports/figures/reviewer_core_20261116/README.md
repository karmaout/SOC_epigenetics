# Figures for the reviewer core requirements

Start with [Core_figures.pdf](Core_figures.pdf): eight figures in reviewer-response order, with PDF bookmarks. Each individual figure is also available as a PDF and PNG. S01-S03 are additional normalization checks.

F02 has six column positions per region. Upregulated DEGs, downregulated DEGs and non-DEGs appear under Fos⁺, then in the same order under Fos⁻. In BLA, “0 genes” marks each empty downregulated class. [Six column means in CPM](source_tables/F02_six_column_means.tsv) · [Within-Fos tests](source_tables/F02_direct_DEG_vs_nonDEG_CPM.tsv) · [Regional tests and Fos interactions](source_tables/F02_regional_DEG_vs_nonDEG_tests.tsv)

Folder 05 contains the eight additional accessibility volcano plots. [Six-comparison overview](05_accessibility_volcano_plots/V07_Accessibility_volcano_overview.pdf) · [FDR overview](05_accessibility_volcano_plots/V08_Accessibility_volcano_FDR_overview.pdf) · [Individual figures and interpretation](05_accessibility_volcano_plots/README.md)

| Reviewer request | Folder / figures |
| --- | --- |
| Average accessibility over upregulated, downregulated and non-DEGs in Fos+ and Fos- neurons | [01: Fos+ versus Fos- within PR](01_Fos_positive_vs_negative_accessibility/), F01-F02 |
| PR versus UR within each Fos population; compare DARs across DEG classes | [02: PR versus UR](02_PR_vs_UR_within_Fos/), F03-F07 |
| Motifs in peaks linked to all Fos+/Fos- DEGs versus GO-selected genes | [03: All-DEG versus GO motifs](03_all_DEGs_vs_GO_motifs/), F08 |
| Supporting normalization checks | [04: Normalization](04_normalization_checks/), S01-S03 |
| Peak-level differential accessibility | [05: Volcano plots](05_accessibility_volcano_plots/README.md), V01-V08 |

The core figures and volcano overviews contain both BLA and pPC; individual volcano plots are region-specific. The motif foreground is based on the Fos+ versus Fos- comparison within PR; it is distinct from PR versus UR within a Fos population.

## Figure index

| ID | Figure | PDF | PNG |
| --- | --- | --- | --- |
| F01 | Average accessibility by DEG class: Fos+ versus Fos- within PR | [PDF](01_Fos_positive_vs_negative_accessibility/F01_PR_FosPositive_vs_FosNegative_accessibility.pdf) | [PNG](01_Fos_positive_vs_negative_accessibility/F01_PR_FosPositive_vs_FosNegative_accessibility.png) |
| F02 | Upregulated, downregulated and non-DEG accessibility by Fos status in BLA and pPC | [PDF](01_Fos_positive_vs_negative_accessibility/F02_PR_direct_DEG_vs_nonDEG_accessibility.pdf) | [PNG](01_Fos_positive_vs_negative_accessibility/F02_PR_direct_DEG_vs_nonDEG_accessibility.png) |
| F02 companion | Animal points grouped by gene class | [PDF](01_Fos_positive_vs_negative_accessibility/by_DEG_direction/F02_PR_accessibility_by_DEG_direction.pdf) | [PNG](01_Fos_positive_vs_negative_accessibility/by_DEG_direction/F02_PR_accessibility_by_DEG_direction.png) |
| F02 companion | Four-column comparison with upregulated and downregulated DEGs pooled | [PDF](01_Fos_positive_vs_negative_accessibility/pooled_DEGs/F02_PR_pooled_DEG_accessibility.pdf) | [PNG](01_Fos_positive_vs_negative_accessibility/pooled_DEGs/F02_PR_pooled_DEG_accessibility.png) |
| F03 | Primary DEG/DAR count summary, drawn from saved results | [PDF](02_PR_vs_UR_within_Fos/F03_PR_vs_UR_DEG_DAR_counts.pdf) | [PNG](02_PR_vs_UR_within_Fos/F03_PR_vs_UR_DEG_DAR_counts.png) |
| F04 | Average accessibility by DEG class: PR versus UR in Fos+ cells | [PDF](02_PR_vs_UR_within_Fos/F04_FosPositive_PR_vs_UR_accessibility.pdf) | [PNG](02_PR_vs_UR_within_Fos/F04_FosPositive_PR_vs_UR_accessibility.png) |
| F05 | Average accessibility by DEG class: PR versus UR in Fos- cells | [PDF](02_PR_vs_UR_within_Fos/F05_FosNegative_PR_vs_UR_accessibility.pdf) | [PNG](02_PR_vs_UR_within_Fos/F05_FosNegative_PR_vs_UR_accessibility.png) |
| F06 | DEG-class accessibility relative to non-DEGs: PR versus UR in Fos- cells | [PDF](02_PR_vs_UR_within_Fos/F06_FosNegative_PR_vs_UR_relative_accessibility.pdf) | [PNG](02_PR_vs_UR_within_Fos/F06_FosNegative_PR_vs_UR_relative_accessibility.png) |
| F07 | DAR counts and denominators by DEG class, drawn from saved results | [PDF](02_PR_vs_UR_within_Fos/F07_PR_vs_UR_DARs_by_DEG_class.pdf) | [PNG](02_PR_vs_UR_within_Fos/F07_PR_vs_UR_DARs_by_DEG_class.png) |
| F08 | AP-1 enrichment: all-DEG and GO sets, genomic and accessible-peak controls | [PDF](03_all_DEGs_vs_GO_motifs/F08_AP1_motif_comparison.pdf) | [PNG](03_all_DEGs_vs_GO_motifs/F08_AP1_motif_comparison.png) |
| S01 | Normalization sensitivity: Fos+ versus Fos- within PR | [PDF](04_normalization_checks/S01_PR_FosPositive_vs_FosNegative_normalization_comparison.pdf) | [PNG](04_normalization_checks/S01_PR_FosPositive_vs_FosNegative_normalization_comparison.png) |
| S02 | Normalization sensitivity: PR versus UR in Fos+ cells | [PDF](04_normalization_checks/S02_FosPositive_PR_vs_UR_normalization_comparison.pdf) | [PNG](04_normalization_checks/S02_FosPositive_PR_vs_UR_normalization_comparison.png) |
| S03 | Normalization sensitivity: PR versus UR in Fos- cells | [PDF](04_normalization_checks/S03_FosNegative_PR_vs_UR_normalization_comparison.pdf) | [PNG](04_normalization_checks/S03_FosNegative_PR_vs_UR_normalization_comparison.png) |

## Reading the figures

- F02 has BLA and pPC columns and separate rows for promoters and all assigned peaks. Each bar is the mean of three animals. Squares show individual animals and open squares mark 02BLA, which contributed one Fos-positive nucleus.
- The user confirmed that each library_id represents one animal. Each animal contributes separate Fos-positive and Fos-negative summaries from distinct nuclei. The existing RNA/ATAC model includes an animal block to account for this shared origin; it does not match individual nuclei. The model and source values were retained.
- F02 uses mean TMM-adjusted ATAC CPM with equal weight per mapped gene within each RNA class. Each bracket compares an upregulated or downregulated class with non-DEGs in the same Fos group. Regional tests average Fos⁺ and Fos⁻ differences equally within each animal. [Six means per region and peak set](source_tables/F02_six_column_means.tsv) · [Within-Fos statistics](source_tables/F02_direct_DEG_vs_nonDEG_CPM.tsv) · [Regional and interaction statistics](source_tables/F02_regional_DEG_vs_nonDEG_tests.tsv)
- The four-column companion combines upregulated and downregulated DEGs. [Pooled within-Fos tests](source_tables/F02_pooled_DEG_vs_nonDEG_by_Fos.tsv) · [Pooled regional tests](source_tables/F02_pooled_DEG_regional_tests.tsv) · [Archived ratio figure](01_Fos_positive_vs_negative_accessibility/F02_PR_FosPositive_vs_FosNegative_relative_accessibility.pdf)
- F04 and F05 show mean accessibility for PR versus UR within each Fos population. F06 shows the corresponding within-sample log-ratio for Fos-negative neurons. CPM scales depend on library normalization.
- Empty categories mean no genes met the DEG thresholds. Neither region has primary PR/UR DEGs in Fos+ cells, and pPC has none in Fos- cells. BLA Fos- has 30 upregulated and 660 downregulated DEGs.
- F03 and F07 summarize the existing primary tables; they are new figures, not new analyses. All four primary PR/UR contrasts have zero DARs. The upregulated-versus-non-DEG enrichment test is consequently uninformative, rather than evidence of equivalence.
- F07 uses only peaks tested in ATAC and assigned to genes tested in the matching RNA contrast. Thus its mapped-gene denominators differ from the total DEG counts in F03.
- F08 includes the primary pseudobulk rows, exploratory SCT cell-level rows, and the historical GO set rerun with comparable controls. Prioritize the pseudobulk all-DEG and GO-subset rows; SCT rows do not provide independent animal replication.
- For all pseudobulk DEGs, AP-1 enrichment remains significant versus genomic controls in both regions, but not versus accessible-peak controls. Separate q values do not directly test whether two gene sets differ.
- Primary gene classes use BH FDR < 0.05 and |log2FC| >= 0.5; non-DEGs have RNA FDR >= 0.05. Proximity annotation does not establish regulatory linkage. Sparse Fos+ sampling remains a limitation, including one BLA PR animal represented by one Fos+ cell.

## Provenance and scope

Seven existing figures were copied byte-for-byte in both formats from `results/reviewer_revision_20261108/plots/`. F01 and F02 use the saved animal-level ATAC values. [plot_reviewer_accessibility.R](plot_reviewer_accessibility.R) builds F01, and [plot_fos_deg_class_means.R](plot_fos_deg_class_means.R) builds the direct F02 comparison and statistics. F03 and F07 use saved summary tables.

V01-V08 were drawn from the six saved primary ATAC result tables. Significance colors use FDR and the original effect-size cutoff in both the unadjusted-P and FDR views. Their separate source hashes and validation are in folder 05.

[source_tables/](source_tables/) contains the original result and sample-support tables and the derived F02 statistics. In `analysis_summary.tsv`, `analysis = all_cells` identifies the primary animal-level models. `AP1_summary.tsv` also retains historical-background rows.

The folder contains actual files and can be copied or shared independently. [manifest.json](manifest.json) records original paths and SHA256 checksums; [verification.json](verification.json) records the collection checks. Collection script: `scripts/collect_reviewer_core_figures.py` (a copy is included here).

No RNA/ATAC models or motif tests were rerun. Trajectory, footprinting and whole-peak motif figures are outside these three requests and are not included.
