# Accessibility by RNA DEG class in Fos⁺ and Fos⁻ VGLUT1 neurons

## Within paired retrieval

This comparison addresses whether genes expressed more highly in Fos⁺ neurons also have relatively more accessible chromatin in Fos⁺ neurons, and whether genes expressed less highly have relatively less accessible chromatin. RNA gene classes came from the animal-blocked Fos⁺ versus Fos⁻ contrast within PR in each region. Upregulated and downregulated genes required BH FDR < 0.05 and |log₂ fold change| ≥ 0.5. Non-DEGs were RNA-tested genes with BH FDR ≥ 0.05. Only genes with a mapped peak contributing counts entered the accessibility summary. [RNA model counts](../../../results/reviewer_revision_20261108/analysis_summary.tsv)

### Six-column comparison by Fos status

F02 shows upregulated DEGs, downregulated DEGs and non-DEGs under Fos⁺, then repeats the same three RNA classes under Fos⁻. For each animal and Fos population, we averaged TMM-adjusted ATAC CPM across the contributing peaks for each gene, then gave each mapped gene equal weight within its RNA class. Bars show the arithmetic mean across three animals and squares show the individual animal means. BLA had no downregulated RNA DEGs, so its two downregulated positions are labeled “0 genes” in each peak set. [F02 PDF](../../figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/F02_PR_direct_DEG_vs_nonDEG_accessibility.pdf) · [Six column means](../../figures/reviewer_core_20261116/source_tables/F02_six_column_means.tsv) · [Animal values by direction](../../figures/reviewer_core_20261116/source_tables/accessibility_by_gene_set_and_animal.tsv)

| Region | Peak set | Up Fos⁺ | Down Fos⁺ | Non-DEG Fos⁺ | Up Fos⁻ | Down Fos⁻ | Non-DEG Fos⁻ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BLA | Promoters | 18.74 | No genes | 23.18 | 31.65 | No genes | 40.71 |
| pPC | Promoters | 18.19 | 14.10 | 16.07 | 37.93 | 30.57 | 34.96 |
| BLA | All assigned peaks | 16.69 | No genes | 14.83 | 24.40 | No genes | 26.19 |
| pPC | All assigned peaks | 10.37 | 7.98 | 10.58 | 20.62 | 16.94 | 22.54 |

In pPC, 239 upregulated, 9,637 non-DEG and 165 downregulated genes had a mapped promoter. Each animal in each Fos population had the promoter ordering upregulated > non-DEG > downregulated. Across all assigned peaks, the upregulated class averaged slightly below non-DEGs in both Fos populations. BLA had six upregulated genes and 8,315 non-DEGs with mapped promoters. The BLA Fos⁺ mean includes animal 02BLA, which contributed one Fos⁺ nucleus. [Animal points grouped by gene class](../../figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/by_DEG_direction/F02_PR_accessibility_by_DEG_direction.pdf)

For each animal, peak set and Fos population, we subtracted the non-DEG mean from the DEG-class mean in CPM. The regional test uses the average of that animal's Fos⁺ and Fos⁻ differences, giving the Fos populations equal weight irrespective of their nucleus counts. A separate interaction test uses the Fos⁺ difference minus the Fos⁻ difference for the same animal. The interaction asks whether the DEG-to-non-DEG gap changes with Fos status. Each test has three independent animal values. [Regional effects, exact P values and FDR](../../figures/reviewer_core_20261116/source_tables/F02_regional_DEG_vs_nonDEG_tests.tsv)

| Region | Peak set | Upregulated minus non-DEG, CPM (regional P) | Downregulated minus non-DEG, CPM (regional P) |
| --- | --- | ---: | ---: |
| BLA | Promoters | −6.75 (0.25) | No downregulated genes |
| pPC | Promoters | +2.55 (0.25) | −3.18 (0.25) |
| BLA | All assigned peaks | +0.03 (1.00) | No downregulated genes |
| pPC | All assigned peaks | −1.06 (0.25) | −4.10 (0.25) |

Each bracket shows the P value for one DEG class versus non-DEGs in the same Fos population. The regional P values appear above the brackets. All are exploratory two-sided sign-flip tests on animal-level contrasts. We enumerated all eight sign assignments for three independent animals, assuming that contrasts are symmetric under the null and holding the RNA gene classes fixed. A contrast and its sign reversal give the same absolute statistic, so the smallest attainable P is 0.25. Benjamini–Hochberg FDR was calculated separately within each peak set for the three estimable regional comparisons, the three Fos interactions, and the six Fos-specific comparisons. The RNA classes were selected in the same animals. [Fos-specific estimates and tests](../../figures/reviewer_core_20261116/source_tables/F02_direct_DEG_vs_nonDEG_CPM.tsv) · [Sign-flip inference](https://pubmed.ncbi.nlm.nih.gov/24530839/)

### Pooled four-column comparison

The pooled companion groups the four bars under Fos⁺ followed by Fos⁻ in BLA and pPC. The y-axis shows mean TMM-adjusted ATAC counts per million (CPM). Each animal contributed distinct Fos⁺ and Fos⁻ nuclei. Within each animal and Fos population, peak CPM was averaged within each gene and then equally across all mapped genes in either the DEG or non-DEG group. Bars are arithmetic means across three animals. [Pooled figure](../../figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/pooled_DEGs/F02_PR_pooled_DEG_accessibility.pdf) · [All plotted animal values](../../figures/reviewer_core_20261116/source_tables/F02_pooled_DEG_accessibility_by_animal.tsv)

| Region | Peak set | DEG Fos⁺ | Non-DEG Fos⁺ | DEG Fos⁻ | Non-DEG Fos⁻ |
| --- | --- | ---: | ---: | ---: | ---: |
| BLA | Promoters | 18.74 | 23.18 | 31.65 | 40.71 |
| pPC | Promoters | 16.52 | 16.07 | 34.93 | 34.96 |
| BLA | All assigned peaks | 16.69 | 14.83 | 24.40 | 26.19 |
| pPC | All assigned peaks | 9.38 | 10.58 | 19.10 | 22.54 |

In BLA, the DEG bar represents six upregulated genes for either peak set. The pPC promoter bar includes 239 upregulated and 165 downregulated genes (404 total). Across all assigned pPC peaks, 251 upregulated and 177 downregulated genes contributed (428 total). Pooling weights the upregulated and downregulated means by their mapped gene counts. Opposing differences can offset each other in this combined mean.

Each bracket tests the within-animal DEG minus non-DEG difference for one Fos population. The regional test averages the two Fos differences within each animal. The interaction test subtracts the Fos⁻ difference from the Fos⁺ difference for that animal. P values are from two-sided sign-flip tests over all eight sign assignments for three animals, conditional on the selected RNA classes and sign symmetry under the null. The smallest attainable P is 0.25. BH FDR is calculated separately for four within-Fos tests, two regional tests and two interaction tests within each peak set. [Within-Fos means and statistics](../../figures/reviewer_core_20261116/source_tables/F02_pooled_DEG_vs_nonDEG_by_Fos.tsv) · [Regional and interaction statistics](../../figures/reviewer_core_20261116/source_tables/F02_pooled_DEG_regional_tests.tsv)

### Earlier within-sample log-ratio analysis

For each animal and Fos population, the earlier score was log₂(mean class accessibility / mean non-DEG accessibility). Subtracting the Fos⁻ score from the Fos⁺ score for each animal and averaging across animals gives the values below. A positive difference means that the class had higher accessibility relative to non-DEGs in Fos⁺ neurons. [Archived ratio figure](../../figures/reviewer_core_20261116/01_Fos_positive_vs_negative_accessibility/F02_PR_FosPositive_vs_FosNegative_relative_accessibility.pdf) · [Animal-level ratio scores](../../../results/reviewer_revision_20261108/tables/accessibility_relative_to_nonDEG.tsv)

| Region and peak set | Mapped up / down / non-DEG genes | Up-class difference | Down-class difference | Exploratory joint P |
| --- | ---: | ---: | ---: | ---: |
| BLA promoters | 6 / 0 / 8,315 | −0.044 | Not estimable | 0.75 |
| pPC promoters | 239 / 165 / 9,637 | +0.081 | +0.017 | 0.50 |
| BLA all assigned peaks | 6 / 0 / 9,012 | +0.293 | Not estimable | 0.50 |
| pPC all assigned peaks | 251 / 177 / 10,687 | +0.106 | +0.009 | 0.25 |

The promoter comparison uses the original ChIPseeker promoter assignments (within 2 kb of the transcription start site). All assigned peaks are a sensitivity analysis. The BLA upregulated-class result changed direction with the peak definition. In pPC, the upregulated class had higher average promoter accessibility than non-DEGs in both populations. Its log₂ ratio rose from +0.117 in Fos⁻ to +0.198 in Fos⁺. The downregulated class had lower average accessibility in both populations. Its log₂ ratio rose slightly, from −0.193 to −0.176. [Full within-PR results](within_PR_Fos_by_DEG_class.tsv)

The exploratory joint test held the RNA-defined gene sets fixed and enumerated all eight ways to change the signs of the three animal-level Fos⁺ minus Fos⁻ contrasts. For each animal, the same sign was applied to the up- and down-class contrasts. The statistic was the sum of squared class-specific mean differences. BLA contributed only the up-versus-non-DEG contrast. The test assumes independent animals and sign symmetry of the difference vectors under the null. The reported P values are nominal. The smallest attainable two-sided P is 0.25. Gene classes were selected in these same animals, and one BLA animal contributed one Fos⁺ nucleus. The test cannot establish equivalence. [BLA sample support](../../../results/reviewer_revision_20261108/qc/BLA_sample_support.tsv) · [Sign-flip inference](https://pubmed.ncbi.nlm.nih.gov/24530839/)

## Retrieval-associated genes defined in all VGLUT1 neurons

The recent BLA PR versus UR RNA comparison identified 27 upregulated and 629 downregulated genes across both Fos groups. This sensitivity analysis used the same regional gene lists in Fos⁺ and Fos⁻ neurons in all six retrieval animals. Peaks were included if they had signal in any of the 12 animal-by-Fos samples. Of the 656 BLA DEGs, 25 upregulated and 524 downregulated genes had a mapped promoter. The non-DEG promoter reference contained 8,704 genes. pPC had no PR versus UR DEGs. [RNA results](../../../results/VGLUT1_DEG/DEG_summary.tsv)

For each Fos population, the PR minus UR contrast compared mean class/non-DEG log₂ scores across the two independent groups of three animals. In BLA, the relative promoter change for upregulated genes was −0.094 in Fos⁺ and +0.053 in Fos⁻ neurons. For downregulated genes it was −0.087 and −0.004, respectively. The state-dependent differences in the PR versus UR response were −0.147 and −0.083. These are descriptive differences for gene sets selected using the same PR/UR comparison. A per-sample library-size factor cancels exactly from the class/non-DEG ratio. [Class summaries](retrieval_DEG_classes_by_Fos.tsv) · [Individual animals](retrieval_DEG_classes_by_animal.tsv)

The original analysis also defined PR-versus-UR RNA gene sets separately within each Fos population. Only BLA Fos⁻ yielded any DEGs under this definition. Its 28 promoter-mapped upregulated genes showed a relative promoter change of +0.048 log₂ and its 553 promoter-mapped downregulated genes showed −0.0015 log₂. Neither region yielded Fos⁺ DEGs in this comparison. For acquisition, the separate pooled PA-versus-UA RNA models yielded no significant DEGs in either region. [Fos-specific comparisons](../../../results/reviewer_revision_20261108/REPORT.md) · [Pooled RNA summary](../../../results/VGLUT1_DEG/DEG_summary.tsv)

From the project root, `Rscript scripts/plot_fos_deg_class_means.R` reproduces F02, its companion figures and their statistics. The earlier ratio tables use `Rscript scripts/check_fos_deg_class_accessibility.R`. [Direct CPM analysis](../../../scripts/plot_fos_deg_class_means.R) · [Ratio analysis](../../../scripts/check_fos_deg_class_accessibility.R)
