# Exploratory RNA trajectory analysis

## Exploratory trajectory analysis

No significant condition-related trajectory differences were detected. Across BLA and pPC, none of 36 animal-level tests passed even uncorrected P < 0.05. Six activity-gene/panel associations passed FDR correction in pPC, but all occurred on trajectories that failed the specified stability checks. They do not establish a learning-related transition.

| Dataset and replication | BLA | pPC |
| --- | --- | --- |
| VGLUT1 cells | 4,311 | 9,241 |
| Animals / animals per condition | 12 / 3 | 12 / 3 |
| Cells: UA / PA / UR / PR | 539 / 852 / 429 / 2,491 | 2,092 / 2,488 / 2,308 / 2,353 |
| Candidate trajectories / stable across tested fits | 3 / 2 | 3 / 0 |

| Primary condition tests | Tests | P < 0.05 | FDR < 0.05 | Smallest P | Smallest q |
| --- | --- | --- | --- | --- | --- |
| BLA | 18 | 0 | 0 | 0.0743 | 0.9695 |
| pPC | 18 | 0 | 0 | 0.4304 | 0.9695 |

![animal_mean_pseudotime.png](plots/animal_mean_pseudotime.png)

UA/PA: unpaired/paired acquisition; UR/PR: unpaired/paired retrieval. Each point is one animal. Tests assessed phase, pairing and their interaction for mean pseudotime and lineage membership. BH correction used all 36 primary tests jointly. The sample size is three animals per condition, regardless of the number of cells.

Manuscript implication: these results do not currently support a claim that learning drives cells along an inferred trajectory. Non-significance also does not establish absence of a biological effect.

## Inferred geometry and stability

Trajectories were fitted in 20 RNA PCs, without condition or Fos labels. UMAP displays those fitted pseudotimes; it was not used to fit the curves. The software term "lineage" identifies a candidate expression path, not a demonstrated cellular lineage.

![BLA_pseudotime_UMAP.png](plots/BLA_pseudotime_UMAP.png)

![PC_pseudotime_UMAP.png](plots/PC_pseudotime_UMAP.png)

| Region / trajectory | 10 PCs rho | 30 PCs rho | Balanced rho | Pass all three? |
| --- | --- | --- | --- | --- |
| BLA / Lineage1 | 0.973 | 0.958 | 0.706 | Yes |
| BLA / Lineage2 | No end match | No end match | 0.985 | No |
| BLA / Lineage3 | 0.997 | 0.998 | 0.992 | Yes |
| pPC / Lineage1 | No end match | 0.624 | 0.632 | No |
| pPC / Lineage2 | 0.543 | 0.454 | -0.451 | No |
| pPC / Lineage3 | 0.830 | 0.191 | -0.203 | No |

Pass: same root/terminal cluster, at least 100 shared high-weight cells and |Spearman rho| >= 0.7 in every sensitivity fit. Balanced fits used 83 cells/animal in BLA and 150 in pPC. PCA and cluster assignments remained fixed in this sensitivity; a fully resampled embedding was not tested. BLA Lineage1 was only just above the correlation threshold in its balanced fit.

## Activity-associated expression patterns

Six of 35 eligible gene/panel-by-trajectory tests passed BH FDR < 0.05, all in pPC. These reflect consistent signs of within-animal associations. Repeated hits for Jun across overlapping branches are not independent biological replications.

![heldout_activity_associations.png](plots/heldout_activity_associations.png)

| Region / trajectory | Gene or panel | Animals* | Median partial rho | BH q |
| --- | --- | --- | --- | --- |
| pPC / Lineage1 | Jun | 12/12 | -0.168 | 0.0034 |
| pPC / Lineage2 | Egr1 | 12/12 | -0.130 | 0.0034 |
| pPC / Lineage2 | 8-gene IEG panel | 12/12 | -0.196 | 0.0034 |
| pPC / Lineage2 | Jun | 12/12 | -0.147 | 0.0034 |
| pPC / Lineage3 | 8-gene IEG panel | 11/12 | -0.069 | 0.0370 |
| pPC / Lineage3 | Jun | 12/12 | -0.087 | 0.0034 |

*Animals with negative association / informative animals. The root direction was chosen computationally; a negative association does not mean that activity falls during learning. All six rows failed the trajectory-stability requirement. No BLA gene/panel association passed FDR correction.

### What this signal can support

The pPC RNA data contain modest activity-associated expression gradients under the primary embedding. The strongest panel association had median partial rho = -0.196. However, pPC pseudotime also correlated with mitochondrial percentage (median within-animal rho approximately -0.46 to -0.51 across branches), and the inferred ordering changed with the sensitivity settings. Gene associations were adjusted for RNA depth and mitochondrial percentage, but residual quality, subtype or library effects remain possible.

The panel contains Fos, Fosb, Jun, Egr1, Egr2, Arc, Nr4a1 and Npas4. These genes and additional related activity genes were excluded from PCA. Junb and Dusp1 were unavailable as RNA gene-symbol rows in both input objects; this is an annotation/availability limitation, not evidence of absent expression. Of 54 possible tests, 19 lacked eight informative animals and were not tested.

## Membership and PR-versus-UR contrasts

![animal_membership_fraction.png](plots/animal_membership_fraction.png)

Membership is the per-animal average of curve weights normalized across the three branches for each cell. Branches overlap; these values are not counts of mutually exclusive neuronal subtypes. No primary or QC-adjusted membership model was significant.

| PR minus UR | Mean pseudotime difference | Exact P | Membership difference | Exact P |
| --- | --- | --- | --- | --- |
| BLA / Lineage1 | -0.017 | 0.90 | +0.088 | 0.20 |
| BLA / Lineage2 | -0.114 | 0.30 | -0.163 | 0.10 |
| BLA / Lineage3 | -0.022 | 0.70 | +0.075 | 0.40 |
| pPC / Lineage1 | -0.009 | 0.80 | +0.025 | 0.80 |
| pPC / Lineage2 | -0.026 | 0.70 | -0.042 | 0.60 |
| pPC / Lineage3 | -0.025 | 0.50 | +0.017 | 0.80 |

These are separate, two-sided exact comparisons of three PR and three UR animals. With only 20 possible group assignments, the smallest attainable P is 0.10. Therefore, these tests cannot reach P < 0.05 at this sample size. PA-versus-UA results and secondary-family BH values are included in the exported table.

### Interpretation and useful follow-up

This analysis gives no robust positive condition result to add to the manuscript. The pPC activity associations can be described as exploratory, with their instability shown. A scientifically motivated next step would be to annotate neuronal subtypes independently and examine activity states within a well-supported subtype. Confirming an ordered learning response would require suitable temporal or other independent evidence; additional algorithm searches alone would not establish direction.

The tested endpoints are mean position and relative branch membership. They do not exhaust every possible distributional or gene-specific condition effect. The current analysis used all VGLUT1 cells and did not fit separate Fos-positive/Fos-negative trajectories.

## Methods and reproducibility

### Inputs and trajectory model

The two original Seurat RDS files were read without modification. Cell, library, behavior-group and animal identifiers were checked against the existing consensus-analysis metadata. The same 12 animals contribute the two regional datasets. Each region was analysed separately. All original cells were retained; there was no additional cell-quality filtering or batch integration.

Existing SCT residual features were used to recompute 30 PCs after excluding the held-out activity panel, additional activity-related genes, and mitochondrial/ribosomal symbols. BLA used 2,925 features and pPC 2,923. A 20-PC, k = 20 neighbor graph and Louvain clustering (resolution 0.3) produced seven clusters per region. Condition and Fos labels did not determine features, clustering or roots. Slingshot used its default root selection, omega = TRUE, approx_points = 150 and maxit = 20. UMAP was visualization only. Seed: 20261110.

### Animal-level condition tests

Raw pseudotime was scaled to 0-1 within each primary branch. Animal mean pseudotime used cells with curve weight >= 0.5 and was weighted by that curve weight. Every animal needed at least 20 such cells; all six branches qualified. Membership used all cells, with weights normalized across branches. Animals received equal regression weight.

Each endpoint was fitted to phase (-0.5 acquisition, +0.5 retrieval), pairing (-0.5 unpaired, +0.5 paired) and their product. Main effects are averages across the other factor; the interaction is (PR-UR)-(PA-UA). Studentized Freedman-Lane tests used 9,999 reduced-model residual permutations plus the observed statistic. These are approximate tests under residual exchangeability, conditional on the learned geometry. BH correction covered 36 primary terms across regions, branches and endpoints. Reported coefficient intervals are ordinary model-based 95% intervals, not simultaneous or permutation intervals.

A separate QC-adjusted family added per-animal mean log1p RNA counts and mitochondrial percentage; none of its 36 tests was significant (minimum q = 0.9861). Other checks used 10/30 PCs, equal-animal curve sampling and leave-one-animal-out coefficient signs. Cluster labels and primary roots were fixed for curve sensitivities. The entire trajectory was not relearned for each omitted animal.

### Held-out activity validation

RNA values were log1p(counts / cell total x 10,000); the panel was the mean over the eight available genes. Within each animal and branch, rank correlations were adjusted for ranked RNA depth and mitochondrial percentage. Eligibility required at least 20 high-weight cells, five expressing cells and nonconstant expression. A two-sided binomial sign test required at least eight informative animals. BH correction covered the 35 eligible gene/panel-by-branch tests as a separate exploratory family. This tests consistency of association signs, not condition specificity.

### Execution, verification and files

Executed locally with R 4.5.3, Seurat 5.5.0 and Slingshot 2.18.0. Slingshot and its two new dependencies are isolated under this result bundle; global packages were not updated. Full settings, software session records, intermediate models, per-cell pseudotimes, per-animal values and all tests are saved under results/trajectory_20261110/.

Independent checks recomputed animal summaries, regression estimates, exact tests, sign tests, BH values and stability flags. SHA256 checks confirmed both source RDS files, three earlier PDF reports and two earlier result manifests were unchanged. Scripts: prepare_trajectory_inputs.R, fit_trajectory.R, test_trajectory_associations.R, verify_trajectory_results.py and build_trajectory_report.py. RUN_ORDER.txt records execution; artifact_manifest.json records output hashes.

### Method references

Slingshot documentation: trajectory fitting and root selection

[Slingshot documentation: trajectory fitting and root selection](https://bioconductor.org/packages/release/bioc/vignettes/slingshot/inst/doc/vignette.html)

Winkler et al. (2014): residual permutation for the general linear model

[Winkler et al. (2014): residual permutation for the general linear model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4010955/)

Squair et al. (2021): biological replication in single-cell differential analysis

[Squair et al. (2021): biological replication in single-cell differential analysis](https://www.nature.com/articles/s41467-021-25960-2)
