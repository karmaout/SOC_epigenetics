# Script index

Run scripts from the project root so existing relative input and output paths resolve. Active script filenames are unchanged; compatibility links preserve their RDS and report paths. Each completed result bundle contains its recorded commands and settings.

| Workflow | Main scripts / records |
| --- | --- |
| Reviewer accessibility volcano plots | [Plot all tested ATAC peaks from saved primary results](plot_reviewer_accessibility_volcanoes.R); [figure index and axis definitions](../reports/figures/reviewer_core_20261116/05_accessibility_volcano_plots/README.md). No model refitting. |
| Reviewer core figure collection | [Collect figures and summaries](collect_reviewer_core_figures.py), [plot direct DEG and non-DEG accessibility means and calculate F02 statistics](plot_fos_deg_class_means.R), [figure index and scope](../reports/figures/reviewer_core_20261116/README.md). |
| Exploratory RNA trajectories | [Prepare RNA inputs](prepare_trajectory_inputs.R), [fit curves and sensitivities](fit_trajectory.R), [animal-level and activity tests](test_trajectory_associations.R), [verify results](verify_trajectory_results.py), [build PDF](build_trajectory_report.py), [run order](../results/trajectory_20261110/RUN_ORDER.txt) |
| All-peak motif enrichment | [Prepare inputs](prepare_all_peak_motifs.py), [HPC runner](run_all_peak_motifs_hpc.sh), [local runner](run_all_peak_motifs_local.py), [validate raw runs](validate_all_peak_motifs.py), [summarize and plot](summarize_all_peak_motifs.R), [build PDF](build_all_peak_motif_report.py), [verify results](verify_all_peak_motif_results.py) |
| Reviewer RNA/ATAC and DEG-linked motifs | [Recorded run order](../results/reviewer_revision_20261108/RUN_ORDER.txt), [RNA/ATAC analysis](run_reviewer_rna_atac.R), [coordination summary](summarize_reviewer_coordination.R), [accessibility plots](plot_reviewer_accessibility.R), [motif reruns](run_reviewer_homer_local.py), [motif summary](summarize_reviewer_motifs.R), [footprinting audit](audit_reviewer_footprinting.py), [build PDF](build_reviewer_results_report.py), [verification](verify_reviewer_results.py) |
| All-VGLUT1 / Fos-positive DARs | [DAR models](run_vglut1_dar.R), [volcano plots](replot_vglut1_volcanoes.R), [full workbook](export_dar_excel.R), [significant-result workbook](export_significant_vglut1_dars_excel.R) |
| All-VGLUT1 DEGs matched to the DAR comparisons | [RNA models](run_vglut1_deg.R), [volcano plots](plot_vglut1_deg.R), [statistics workbook](build_vglut1_deg_workbook.mjs) |
| BLA/pPC consensus DARs | [Prepare intervals](prepare_bla_pc_consensus_inputs.R), [remote recount](remote_recount_bla_pc_consensus.sh), [primary recount](remote_count_bla_pc_consensus_primary.sh), [models](run_bla_pc_consensus_dar.R), [workbook](build_bla_pc_consensus_dar_workbook.R), [interaction plots](plot_bla_pc_acquisition_interaction_peaks.R) |
| Original analysis code | [legacy/](legacy/): the five original root-level R scripts; [footprinting/](footprinting/): the original shell pipeline moved as a unit |
| Workspace maintenance | [One-time organizer](organize_workspace_20261108.py) and its [move log](../archive/organization_20261108/moves.json) |

Supporting inspection, normalization, extraction and evidence-collection scripts remain beside their workflow entry points. The original R scripts expect objects in the R session; the footprinting shell scripts retain their original HPC configuration. The organization pass did not rerun these analyses or change their scientific settings.

The one-time organizer refuses to run again once its archive exists. The recorded run order and historical reports may show pre-organization paths; the [location map](../archive/organization_20261108/file_locations.tsv) records their current locations.
