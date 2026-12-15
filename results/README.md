# Analysis bundle index

The seven analysis bundles use their original internal paths. Their dated manifests also cover locally held inputs, software installations, intermediate files and previous attempts. For the final tables and figures, use the [report collection](../reports/README.md).

| Bundle | Question / scope | Main entry points |
| --- | --- | --- |
| [trajectory_20261110](trajectory_20261110/REPORT.md) | Exploratory RNA trajectories in all VGLUT1 cells, condition tests using animals as replicates, held-out activity genes and stability checks | [Condition tests](trajectory_20261110/tables/condition_association_tests.tsv), [activity tests](trajectory_20261110/tables/heldout_activity_association_tests.tsv), [stability](trajectory_20261110/qc/trajectory_stability_summary.tsv) |
| [all_peaks_motifs_20261108](all_peaks_motifs_20261108/REPORT.md) | Motif enrichment across every regional ATAC peak, with genomic controls and no DEG/GO filter | [All models](all_peaks_motifs_20261108/tables/all_known_motif_results.tsv), [AP-1 models](all_peaks_motifs_20261108/tables/AP1_motif_results.tsv), [region summary](all_peaks_motifs_20261108/tables/region_summary.tsv) |
| [reviewer_revision_20261108](reviewer_revision_20261108/REPORT.md) | RNA/ATAC coordination; PR/UR within each Fos group; Fos+/Fos- within PR; DEG/GO motif comparisons; footprinting audit | [DEG/DAR summary](reviewer_revision_20261108/analysis_summary.tsv), [AP-1 comparisons](reviewer_revision_20261108/motifs/AP1_summary.tsv), [footprinting directions](reviewer_revision_20261108/footprinting/AP1_direction_audit.tsv) |
| [VGLUT1_DAR](VGLUT1_DAR/README.md) | Paired versus unpaired accessibility in all VGLUT1 neurons, separately by region and phase | [DAR summary](VGLUT1_DAR/DAR_summary.tsv), [full tables](VGLUT1_DAR/tables/), [plots](VGLUT1_DAR/plots/) |
| [VGLUT1_DEG](VGLUT1_DEG/README.md) | Paired versus unpaired RNA expression in the same animals and all-VGLUT1 populations as the DAR models | [Statistics workbook](VGLUT1_DEG/VGLUT1_DEG_statistics.xlsx), [gene-level tables](VGLUT1_DEG/tables/), [volcano plots](VGLUT1_DEG/plots/) |
| [VGLUT1_Fos_positive_DAR](VGLUT1_Fos_positive_DAR/REPORT.md) | Paired versus unpaired accessibility within Fos-positive VGLUT1 neurons | [DAR summary](VGLUT1_Fos_positive_DAR/DAR_summary.tsv), [full tables](VGLUT1_Fos_positive_DAR/tables/), [sample support](VGLUT1_Fos_positive_DAR/qc/) |
| [BLA_PC_consensus_DAR](BLA_PC_consensus_DAR/REPORT.md) | BLA/pPC contrasts and region-by-pairing interactions after recounting common peak intervals | [Workbook builder](../scripts/build_bla_pc_consensus_dar_workbook.R), [DAR summary](BLA_PC_consensus_DAR/DAR_summary.tsv), [plots](BLA_PC_consensus_DAR/plots/) |

## Reading the reviewer results

In the differential summary, `analysis = all_cells` identifies the primary animal-level pseudobulk fits. `min5_cells_sensitivity` rows and separate SCT cell-level files are sensitivity or exploratory analyses. Keep their gene sets distinct.

The BLA 81-peak motif foreground is linked to six pseudobulk DEGs; it is not the all-peak foreground. Genomic and accessible-peak backgrounds answer different enrichment questions. The all-peak analysis includes all 106,444 BLA and 109,395 pPC targets and retains them through normalization.

The Fos-positive DAR bundle tests paired versus unpaired conditions within Fos+ cells. The reviewer bundle also contains the separate Fos+ versus Fos- comparison within PR.

## Reproducibility records

- RNA trajectories: [analysis plan](trajectory_20261110/analysis_plan.json), [run order](trajectory_20261110/RUN_ORDER.txt), [verification](trajectory_20261110/qc/verification.json), [artifact manifest](trajectory_20261110/artifact_manifest.json). Separate exploratory analysis; no earlier result bundle was recomputed.
- Reviewer rerun: [run order](reviewer_revision_20261108/RUN_ORDER.txt), [20 completed motif runs](reviewer_revision_20261108/motifs/local_run_manifest.json), [verification](reviewer_revision_20261108/qc/final_verification.json), [artifact manifest](reviewer_revision_20261108/artifact_manifest.tsv).
- All-peak analysis: [input manifest](all_peaks_motifs_20261108/input_manifest.json), [execution status](all_peaks_motifs_20261108/execution_status.json), [BLA validation](all_peaks_motifs_20261108/homer/BLA/validation.json), [pPC validation](all_peaks_motifs_20261108/homer/PC/validation.json), [artifact manifest](all_peaks_motifs_20261108/artifact_manifest.json).
- Earlier DAR bundles retain their `analysis_manifest.rds`, `sessionInfo.txt`, QC and count matrices.

The [20 completed DEG/GO motif runs](reviewer_revision_20261108/motifs/homer_10k/) include HOMER results, sequence weights and run manifests. Files from the interrupted 100k-control attempt are archived locally.

The 8 November RNA/ATAC manifest records the earlier version of `scripts/plot_reviewer_accessibility.R`. The current script matches the copy and SHA256 in the [16 November core figure collection](../reports/figures/reviewer_core_20261116/manifest.json).
