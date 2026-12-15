# Chromatin accessibility volcano plots

Start with the [six-panel overview](V07_Accessibility_volcano_overview.pdf) ([PNG](V07_Accessibility_volcano_overview.png)). The [FDR overview](V08_Accessibility_volcano_FDR_overview.pdf) ([PNG](V08_Accessibility_volcano_FDR_overview.png)) shows the same peaks with adjusted P values on the vertical axis.

Each dot is one ATAC peak tested in the saved primary animal-level edgeR model. Every tested peak is shown, including peaks without a matched RNA gene. No statistical model was rerun, and no significance threshold was relaxed.

## Comparisons

| Figure | Region and comparison | Tested peaks | Higher / lower accessibility | PDF | PNG |
| --- | --- | ---: | --- | --- | --- |
| V01 | BLA: PR versus UR in Fos+ cells | 3,848 | 0 / 0 | [PDF](V01_BLA_FosPositive_PR_vs_UR_ATAC_volcano.pdf) | [PNG](V01_BLA_FosPositive_PR_vs_UR_ATAC_volcano.png) |
| V02 | pPC: PR versus UR in Fos+ cells | 7,851 | 0 / 0 | [PDF](V02_PC_FosPositive_PR_vs_UR_ATAC_volcano.pdf) | [PNG](V02_PC_FosPositive_PR_vs_UR_ATAC_volcano.png) |
| V03 | BLA: PR versus UR in Fos- cells | 101,454 | 0 / 0 | [PDF](V03_BLA_FosNegative_PR_vs_UR_ATAC_volcano.pdf) | [PNG](V03_BLA_FosNegative_PR_vs_UR_ATAC_volcano.png) |
| V04 | pPC: PR versus UR in Fos- cells | 108,274 | 0 / 0 | [PDF](V04_PC_FosNegative_PR_vs_UR_ATAC_volcano.pdf) | [PNG](V04_PC_FosNegative_PR_vs_UR_ATAC_volcano.png) |
| V05 | BLA: Fos+ versus Fos- within PR | 92,774 | 0 / 0 | [PDF](V05_BLA_PR_FosPositive_vs_FosNegative_ATAC_volcano.pdf) | [PNG](V05_BLA_PR_FosPositive_vs_FosNegative_ATAC_volcano.png) |
| V06 | pPC: Fos+ versus Fos- within PR | 101,818 | 0 / 1 | [PDF](V06_PC_PR_FosPositive_vs_FosNegative_ATAC_volcano.pdf) | [PNG](V06_PC_PR_FosPositive_vs_FosNegative_ATAC_volcano.png) |

## Axes and colors

- The x-axis is log2 accessibility fold change. Positive values mean higher accessibility in PR for V01-V04 and in Fos+ for V05-V06.
- V01-V07 use -log10(unadjusted P). A high point alone does not establish significance after multiple-testing correction.
- V08 uses -log10(BH-adjusted P/FDR); the horizontal dashed line is FDR = 0.05. Many points lie near zero because their adjusted P values are close to one.
- Red and blue points meet both FDR < 0.05 and |log2FC| >= 0.5. Gray points do not meet both criteria. Vertical dashed lines mark log2FC = -0.5 and +0.5. Colors describe accessibility, not RNA DEG classes.
- Axes are shared across all six comparisons within each overview. The number of tested peaks differs because each saved contrast used its own count filtering; sparse Fos+ pseudobulks retain fewer peaks. Untested peaks are not plotted and should not be interpreted as inaccessible.

The single significant peak is `9-10664563-10665456` in pPC Fos+ versus Fos- within PR (log2FC = -1.7549; FDR = 0.00125076): lower accessibility in Fos+. It is labelled by coordinates because its legacy gene annotation does not match a tested RNA feature. [Significant-peak table](significant_ATAC_peaks.tsv).

These plots show the distribution of peak-level differential accessibility. The existing mean-accessibility figures remain the direct summaries for the reviewer's comparison across upregulated, downregulated and non-DEG gene sets. Zero significant DARs does not establish unchanged accessibility, especially with sparse Fos+ sampling.

## Provenance

Inputs: the six `*_all_cells_ATAC.tsv` tables in `results/reviewer_revision_20261108/tables/`. Their SHA256 hashes were verified against that analysis's original artifact manifest. [Input manifest](input_manifest.json), [plotted counts](volcano_summary.tsv), [validation](verification.json), [software session](sessionInfo.txt).

Run `Rscript scripts/plot_reviewer_accessibility_volcanoes.R` from the project root to recreate the plots. Copies of the [plotting script](plot_reviewer_accessibility_volcanoes.R) and its [shared style helper](vglut1_volcano_style.R) are included. The plot script writes only this volcano subfolder; the original results and earlier figures remain unchanged.
