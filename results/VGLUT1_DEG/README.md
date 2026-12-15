# Differential gene expression in all VGLUT1 neurons

Direct comparisons of paired and unpaired conditions yielded 656 DEGs during BLA retrieval. Of these, 27 genes had higher and 629 had lower RNA expression in PR than UR. No genes met both thresholds in the other three comparisons.

| Region | Comparison | Genes tested | Up in paired | Down in paired | Significant ATAC peaks in the matched DAR analysis |
| --- | --- | ---: | ---: | ---: | ---: |
| BLA | PA vs UA | 10,611 | 0 | 0 | 2 |
| BLA | PR vs UR | 11,285 | 27 | 629 | 0 |
| pPC | PA vs UA | 13,393 | 0 | 0 | 1 |
| pPC | PR vs UR | 13,255 | 0 | 0 | 0 |

PA and UA denote paired and unpaired acquisition. PR and UR denote paired and unpaired retrieval. The ATAC column gives significant whole peaks from the original animal-level models. [RNA summary](DEG_summary.tsv) · [Original DAR summary](../VGLUT1_DAR/DAR_summary.tsv)

## Figures and statistical tables

- The four-panel volcano uses the same FDR axis as the all-VGLUT1 DAR plots. Each point represents one tested gene. The vertical lines mark log₂ fold changes of −0.5 and +0.5, and the horizontal line marks FDR 0.05. Three panels lie near zero on this axis because their adjusted P values are close to one. [FDR volcano PDF](plots/VGLUT1_DEG_volcano_FDR.pdf) · [300-dpi PNG](plots/VGLUT1_DEG_volcano_FDR.png)
- The raw-P volcano shows the same genes with unadjusted P values on the vertical axis. Both versions use the same FDR and fold-change criteria for color. They outline Fam111a for comparison with its ATAC figure and label up to three significant genes per direction with the smallest raw P values. [Raw-P volcano PDF](plots/VGLUT1_DEG_volcano_raw_P.pdf) · [300-dpi PNG](plots/VGLUT1_DEG_volcano_raw_P.png) · [Individual FDR plots](plots/)
- The workbook includes the summary, a filterable list of significant genes, the complete statistics for each comparison and the animal libraries. The full tables are sorted by BH FDR and then raw P. [Excel workbook](VGLUT1_DEG_statistics.xlsx) · [Significant DEGs TSV](tables/significant_DEGs.tsv)
- Full tables are also available as TSV files. [BLA PA vs UA](tables/BLA_PA_vs_UA.tsv) · [BLA PR vs UR](tables/BLA_PR_vs_UR.tsv) · [pPC PA vs UA](tables/pPC_PA_vs_UA.tsv) · [pPC PR vs UR](tables/pPC_PR_vs_UR.tsv)

## Design and normalization

The analysis used the raw RNA count layer of the same regional VGLUT1 RDS objects as the DAR analysis. It included both Fos populations together and matched the DAR animal IDs, condition labels and nucleus counts. Raw UMI counts were summed by animal. BLA and pPC were analyzed separately, with an independent model for each phase. Each comparison used three animals per condition. For BLA retrieval, 2,491 PR nuclei and 429 UR nuclei contributed to the six animal libraries. [Sample sizes, RNA depths and TMM factors](animal_libraries.tsv)

Each fit started with 25,627 RNA features. Low-expression genes were removed with edgeR `filterByExpr` using `min.count = 10` and `min.total.count = 15`. Filtered library sizes were recalculated. Each six-animal model used TMM normalization, robust dispersion estimation, robust quasi-likelihood fitting and an edgeR quasi-likelihood F-test. BH adjustment covered every tested gene within that region and phase. A DEG required BH FDR < 0.05 and |log₂ fold change| ≥ 0.5. [Matching DAR design](../VGLUT1_DAR/README.md) · [RNA analysis script](../../scripts/run_vglut1_deg.R)

| Field | Meaning |
| --- | --- |
| `gene` | Gene symbol or feature identifier as stored in the RNA assay |
| `logFC` | Model-estimated log₂ expression fold change for PA over UA or PR over UR |
| `logCPM` | edgeR average log₂ CPM across the six animal libraries |
| `F`, `PValue`, `FDR` | Quasi-likelihood F statistic, raw P value, and Benjamini–Hochberg adjusted P value |
| `mean_CPM_paired`, `mean_CPM_unpaired` | Arithmetic mean of the three TMM-normalized animal CPM values in each condition |
| `DEG_status` | Up, Down, or Not DEG using both thresholds |

## Reproducibility

The source MD5 hashes matched the DAR records. BLA `b6be3fa1c214e942d3eb7e34c47d288b`. pPC `51af4ec2ba488ce3a73697f4e2b46b2c`. Independent checks summed the raw acquisition RNA counts separately for each animal and recombined the saved Fos-positive and Fos-negative retrieval counts for each animal. Refitting all four models with unpaired controls as the reference reproduced every DEG call across 48,544 gene-by-comparison tests. Acquisition Fam111a statistics also matched the previous targeted check within 10⁻⁷. [Earlier Fam111a RNA results](../../reports/tables/Fam111a_acquisition_RNA.tsv) · [R package versions](sessionInfo.txt)

Run the following from the project root. The workbook export uses the Codex runtime installation of `@oai/artifact-tool`.

```sh
Rscript scripts/run_vglut1_deg.R
Rscript scripts/plot_vglut1_deg.R
"$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node" scripts/build_vglut1_deg_workbook.mjs results/VGLUT1_DEG
```
