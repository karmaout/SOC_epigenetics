# Reports and selected results

## PDF reports

| Report | Use |
| --- | --- |
| [Manuscript bZIP/AP-1 motif tables](tables/HOMER_motif_tables_20261117/HOMER_motif_tables.pdf) | Six caption-free tables sorted by HOMER q value, with 11 BLA and 14 pPC motifs. [Workbook and individual tables](tables/HOMER_motif_tables_20261117/README.md) |
| [Reviewer core figures: combined PDF](figures/reviewer_core_20261116/Core_figures.pdf) | Eight figures matching the three core reviewer requests; individual PDF/PNG files and normalization checks in the [collection](figures/reviewer_core_20261116/README.md) |
| [Exploratory RNA trajectories](pdf/SOC_exploratory_trajectory_analysis_20261110.pdf) | No significant animal-level condition effects; tentative pPC activity associations and trajectory stability checks |
| [All-peak motif enrichment](pdf/SOC_all_peaks_motif_enrichment_20261108.pdf) | Complete regional peak sets, AP-1 and other motifs, methods and comparison with DEG-linked results |
| [Reviewer analysis results](pdf/SOC_reviewer_analysis_results_20261108.pdf) | Completed RNA/ATAC, DEG-linked motif and footprinting analyses |

## Key tables

| Analysis | Tables |
| --- | --- |
| Manuscript bZIP/AP-1 motif tables | [Illustrated workbook with 6,294 full results](tables/HOMER_motif_tables_20261117/HOMER_motif_tables.xlsx), [PDF and table collection](tables/HOMER_motif_tables_20261117/README.md) |
| RNA trajectories | [Condition tests](tables/trajectory_condition_tests.tsv), [PR/UR and PA/UA exact tests](tables/trajectory_within_phase_tests.tsv), [held-out activity associations](tables/trajectory_activity_tests.tsv), [stability summary](tables/trajectory_stability.tsv) |
| All-peak motifs | [All 2,098 regional tests](tables/all_peaks_all_motifs.tsv), [16 AP-1 rows](tables/all_peaks_AP1.tsv), [region summary](tables/all_peaks_summary.tsv) |
| Reviewer DEGs and DARs | [Summary](tables/reviewer_DEG_DAR_summary.tsv), [DAR rates by DEG class](tables/reviewer_DAR_by_DEG_class.tsv), [Fisher tests](tables/reviewer_DAR_DEG_Fisher_tests.tsv) |
| All-VGLUT1 DEGs matched to the DAR comparisons | [Statistics workbook](spreadsheets/VGLUT1_DEG_statistics.xlsx), [summary](tables/all_VGLUT1_DEG_summary.tsv), [significant genes](../results/VGLUT1_DEG/tables/significant_DEGs.tsv) |
| Fam111a during acquisition in all VGLUT1 neurons | [Animal-level RNA test](tables/Fam111a_acquisition_RNA.tsv), [three significant ATAC peaks with Signac and ChIPseeker annotations](tables/Fam111a_acquisition_ATAC.tsv), [analysis script](../scripts/check_fam111a_acquisition.R) |
| RNA/ATAC coordination | [F02 by DEG direction and Fos status](figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/F02_PR_direct_DEG_vs_nonDEG_accessibility.pdf), [six column means](figures/reviewer_core_20261116/source_tables/F02_six_column_means.tsv), [within-Fos statistics](figures/reviewer_core_20261116/source_tables/F02_direct_DEG_vs_nonDEG_CPM.tsv), [regional and interaction tests](figures/reviewer_core_20261116/source_tables/F02_regional_DEG_vs_nonDEG_tests.tsv), [pooled four-column figure](figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/pooled_DEGs/F02_PR_pooled_DEG_accessibility.pdf), [methods and interpretation](tables/Fos_DEG_class_accessibility/README.md), [relative accessibility changes](tables/reviewer_accessibility_relative_changes.tsv), [gene-level coordination](tables/reviewer_gene_RNA_ATAC_coordination.tsv) |
| DEG/GO motifs | [AP-1 comparison across gene sets and backgrounds](tables/reviewer_AP1_comparison.tsv) |
| Footprinting audit | [Matched AP-1 motif directions](tables/footprinting_AP1_direction_audit.tsv) |
| Other DAR analyses | [All VGLUT1](tables/all_VGLUT1_DAR_summary.tsv), [Fos-positive](tables/Fos_positive_DAR_summary.tsv), [BLA/pPC consensus](tables/BLA_pPC_consensus_DAR_summary.tsv) |

## Spreadsheets

- [All VGLUT1 DAR results](spreadsheets/VGLUT1_DAR_all_results.xlsx)
- [Significant DARs and BLA/pPC results](spreadsheets/VGLUT1_significant_DARs_BLA_PC.xlsx)
- The [consensus-peak workbook builder](../scripts/build_bla_pc_consensus_dar_workbook.R) generates the large consensus DAR workbook locally.

## Figures

- [Chromatin accessibility at the Fam111a locus](figures/Fam111a_promoter/README.md) in all VGLUT1 neurons, with ATAC insertion profiles and individual animal values for the two promoter peaks and the distal intergenic peak in BLA and pPC.
- [Accessibility volcano plots](figures/reviewer_core_20261116/05_accessibility_volcano_plots/README.md): six primary comparisons, with standard and FDR overviews.
- [Reviewer core figure collection](figures/reviewer_core_20261116/README.md): standalone copies grouped by reviewer request, with source tables and checksums.
- [Exploratory RNA trajectory figures](figures/trajectory/)
- [All-peak motif figures](figures/all_peaks_motifs/)
- [Reviewer RNA/ATAC, motif and footprinting figures](figures/reviewer_revision/)
- [All-VGLUT1 DAR figures](figures/all_VGLUT1_DAR/)
- [All-VGLUT1 DEG volcano plots](figures/all_VGLUT1_DEG/VGLUT1_DEG_volcano_FDR.pdf) for PA vs UA and PR vs UR in BLA and pPC. [Raw-P view](figures/all_VGLUT1_DEG/VGLUT1_DEG_volcano_raw_P.pdf)
- [Fos-positive DAR figures](figures/Fos_positive_DAR/)
- [BLA/pPC consensus-peak figures](figures/BLA_pPC_consensus_DAR/)

The reviewer core figure collection contains standalone copies and can be shared as a folder. Many of the listed tables, figure folders and the consensus workbook link to source files in `results/`. Keep `reports/` and `results/` together when moving the workspace. The PDFs and other workbooks can be copied individually for sharing.

See the [analysis bundle index](../results/README.md) for the exact contrast and background behind each result. `vglut1_dar_excel/` is a compatibility link to `spreadsheets/` for the existing export scripts.
