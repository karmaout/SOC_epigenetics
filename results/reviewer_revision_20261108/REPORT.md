# SOC reviewer analysis results

## SOC reviewer analysesResults and interpretation

Completed RNA/ATAC comparisons, expanded motif enrichment, and PR/UR footprinting provenance audit. New analyses are saved separately from the original RDS files and historical results.

### Primary differential results

| Region / comparison | RNA up | RNA down | ATAC up | ATAC down |
| --- | --- | --- | --- | --- |
| BLA: Fos+; PR vs UR | 0 | 0 | 0 | 0 |
| BLA: Fos-; PR vs UR | 30 | 660 | 0 | 0 |
| BLA: Fos+ vs Fos-; PR | 6 | 0 | 0 | 0 |
| pPC: Fos+; PR vs UR | 0 | 0 | 0 | 0 |
| pPC: Fos-; PR vs UR | 0 | 0 | 0 | 0 |
| pPC: Fos+ vs Fos-; PR | 260 | 190 | 0 | 1 |

Animal-level pseudobulk edgeR models; BH FDR < 0.05 and absolute log2 fold change >= 0.5. Positive effects mean PR > UR, or Fos+ > Fos- within PR. Each primary contrast has three animals per condition or three paired animals.

### What the three analyses establish

Coordination: No consistent pattern of increased accessibility at upregulated genes and decreased accessibility at downregulated genes was demonstrated. Primary PR/UR analyses detected no DARs in either Fos population; this is not evidence of unchanged chromatin.

BLA, all pseudobulk DEGs: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic 0.0133, accessible 1.

pPC, all pseudobulk DEGs: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic <0.00005, accessible 0.105.

Footprinting: No computational PR/UR swap was found. Barcode assignments, BAM read groups, successful TOBIAS commands, contrast order, and plotting signs agree. Selected AP-1-family motifs retain PR-higher scores in BLA and UR-higher scores in pPC.

Main limitation: Sparse Fos+ sampling, especially one BLA PR animal with one cell. Motif controls were sampled reproducibly (10,000 sequences before overlap exclusion); footprinting uses pooled condition signals.

## Design and sample support

Analyses use raw RNA and ATAC count matrices from BLA_VGLUT1.rds and PC_VGLUT1.rds. The saved IEG1 > 0 classification defines Fos+; IEG1 <= 0 defines Fos-. These are operational labels inherited from the analysis, not new measurements of FOS protein. Fos expression itself is not independent validation of this grouping.

| Region | PR library IDs | PR Fos+ cells | UR library IDs | UR Fos+ cells |
| --- | --- | --- | --- | --- |
| BLA | 02BLA, 82BLA, 91BLA | 1, 30, 24 | 90BLA, 93BLA, 95BLA | 3, 7, 7 |
| pPC | PR1, PR2, PR3 | 24, 12, 30 | UR1, UR2, UR3 | 21, 3, 54 |

### Models and gene classes

Counts were summed within each library and Fos class. PR/UR comparisons used an unpaired group model; Fos+/Fos- within PR used a library-blocked paired model. Robust edgeR quasi-likelihood testing and TMM normalization were applied separately to each region, assay, and contrast.

RNA filtering used filterByExpr(min.count=10, min.total.count=15); ATAC used min.count=3, min.total.count=10. BH correction covers every tested feature within each model. Up/down classes require FDR < 0.05 and |log2FC| >= 0.5. Non-DEGs are tested genes with FDR >= 0.05. Significant genes below the effect cutoff form a separate class and are excluded from the non-DEG comparator.

### Accessibility summaries

Original ChIPseeker peak-to-gene annotations were matched exactly to the RDS peak universes. Promoter annotations within +/- 2 kb of a TSS and all assigned peaks were summarized separately. Normalized CPM was averaged over peaks within each gene, then equally over genes within a class; points represent animals. Only genes with an available mapped peak enter these plots. Proximity annotation does not establish a regulatory link.

### Sensitivity and verification

Excluding pseudobulks with fewer than five cells leaves two BLA PR and two BLA UR Fos+ animals. The within-PR BLA comparison then has two complete pairs: its RNA DEG count changes from 6 to 39, demonstrating instability. A single BLA PR/UR Fos+ DAR appears only in this sensitivity run (chr12:46574843-46575671, near Zfp605). It is not a primary finding.

TMMwsp refits preserve the primary DAR counts. TMM, TMMwsp, and depth-only CPM give different overall accessibility scales, so the plots cannot establish global opening or closing. The within-animal DEG-class/non-DEG ratio cancels a common library-size multiplier. Sample MDS and all normalization factors are exported.

Original Fos+ PR/UR DAR tables were reproduced within numerical tolerance (< 10^-6 for logFC, P and FDR); the original RDS MD5 checksums remain unchanged.

## Fos+ versus Fos- within PR

![PR_FosPositive_vs_FosNegative_accessibility.png](plots/PR_FosPositive_vs_FosNegative_accessibility.png)

This is the comparison underlying the reviewer's original coordination request. Gene sets are defined by the matching animal-level RNA comparison, separately for BLA and pPC. Empty categories indicate that no DEGs met the specified thresholds.

| Relative promoter accessibility change* | Upregulated | Downregulated |
| --- | --- | --- |
| BLA Fos+ minus Fos- | -0.044 | Not estimable: no down-DEGs |
| pPC Fos+ minus Fos- | +0.081 | +0.017 |

*Difference between group means of log2(DEG-class mean accessibility / non-DEG mean accessibility) calculated within each animal. Values are descriptive; there is no gene-level or cell-level significance claim. The pPC upregulated class has a small relative increase, while the downregulated class does not show a corresponding decrease.

BLA changes depend on the peak definition: its upregulated class changes by +0.293 for all assigned peaks but -0.044 for promoters. This inconsistency and the one-cell sample limit a coordinated-regulation interpretation.

## PR versus UR within each Fos class

![FosNegative_PR_vs_UR_accessibility.png](plots/FosNegative_PR_vs_UR_accessibility.png)

Fos-: BLA has 30 upregulated and 660 downregulated genes; pPC has no significant DEGs. BLA promoter accessibility relative to non-DEGs changes by +0.048 for the upregulated class and -0.0015 for the downregulated class. These small descriptive shifts do not demonstrate coordinated opening and closing.

Fos+: Neither region has significant PR/UR DEGs under the primary model, so up/down gene-set averages and enrichment comparisons cannot be estimated. The exported Fos+ plots show non-DEGs and retain empty DEG categories.

DAR versus DEG-class comparison: All four primary PR/UR analyses have zero DARs. For the within-PR analysis, the one pPC decreased DAR (chr9:10664563-10665456; log2FC -1.755, FDR 0.00125) carries the legacy annotation Girdinl1 / ENSRNOG00000048686, which does not match a tested RNA feature. It is reported separately rather than silently assigned to a DEG class.

Consequently, every DEG/non-DEG category has zero mapped DAR-positive genes. Odds ratios and enrichment P values are left non-estimable in the final Fisher-test table. This analysis supplies no evidence for DAR enrichment in upregulated genes and cannot establish biological equivalence.

## Motif design and gene-set provenance

Known-motif enrichment was rerun on accessible peaks assigned to all Fos+/Fos- DEGs within PR, separately in BLA and pPC. The matched GO subset is the intersection of those current DEGs with the historical 37-gene GO list. Both increased and decreased DEGs are included in the all-DEG set.

| Region | Gene-set definition | Genes | Input peaks |
| --- | --- | --- | --- |
| BLA | Pseudobulk: all DEGs | 6 | 81 |
| BLA | Pseudobulk: matched GO subset | 2 | 14 |
| BLA | SCT cell-level: all DEGs | 34 | 290 |
| BLA | SCT cell-level: matched GO subset | 6 | 71 |
| BLA | Historical GO input (unchanged) | 37 | 325 |
| pPC | Pseudobulk: all DEGs | 450 | 4199 |
| pPC | Pseudobulk: matched GO subset | 29 | 292 |
| pPC | SCT cell-level: all DEGs | 107 | 984 |
| pPC | SCT cell-level: matched GO subset | 27 | 256 |
| pPC | Historical GO input (unchanged) | 37 | 375 |

The historical BLA and pPC GO inputs both use the same combined 37 genes. They are not strictly region-specific GO-selected DEG lists. The saved correlation script contains PR lists of 55 BLA and 86 pPC genes, whereas the manuscript reports 55 and 110. These discrepancies were preserved and documented rather than silently resolved.

The SCT sensitivity analysis was reconstructed with Seurat Wilcoxon testing, min.pct=0.01, adjusted P < 0.05 and |log2FC| >= 0.5. It yields 34 BLA DEGs (all up) and 107 pPC DEGs (98 up, 9 down); it is exploratory because cells are not independent animal replicates. It is not an exact reproduction of the manuscript DEG lists.

HOMER v5.1, the recovered motif database (1,049 entries / 1,047 distinct names), binomial scoring, GC and 3-mer normalization, and HOMER-reported adjusted q values were used. Reference windows follow HOMER -size 200 coordinates exactly (201 bases with its inclusive interval convention), verified against HOMER conversion scripts and samtools extraction.

Each gene set was tested against fixed genomic and region-specific accessible-peak control pools, sampled with seed 20261108 (10,000 sequences before excluding overlapping target windows). All 20 comparisons completed. These controls differ from the historical default genomic run; the historical GO input was therefore rerun under the same new controls as the all-DEG sets.

HOMER removes unmatched GC bins during normalization. Exact retained counts are in qc/motif_background_counts.tsv; the pPC pseudobulk genomic run retains 4,167 of 4,199 target windows. HOMER table headers infer totals from rounded percentages and can differ slightly from actual counts.

## AP-1 enrichment after expanding the set

![AP1_motif_comparison.png](plots/AP1_motif_comparison.png)

The plot summarizes eight motif labels: AP-1, Jun-AP1, Fos, Fosl2, Fra1, Fra2, JunB and JunD. Related c-Jun-CRE and composite NFAT:AP1/CEBP:AP1 results are exported separately. HOMER-reported q values preserve comparability with the historical output. Its forward cumulative-maximum adjustment is more conservative than standard BH; independently recalculated BH values are also exported. Printed zero q values are shown as <0.00005.

The BLA animal-level result is supported by one of eight motifs (Jun-AP1); pPC has eight of eight. Standard BH gives the same AP-1 significance calls across these comparisons. The BLA result should remain qualified given its six-gene input and sparse Fos+ sampling.

BLA, animal-level all-DEG set: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic 0.0133, accessible 1.

BLA, reconstructed SCT all-DEG set: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic <0.00005, accessible 1.

pPC, animal-level all-DEG set: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic <0.00005, accessible 0.105.

pPC, reconstructed SCT all-DEG set: AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls. Best HOMER-reported q: genomic <0.00005, accessible 0.93.

Genomic controls ask whether these sequences carry more AP-1 motifs than genomic controls. Accessible-peak controls ask whether the enrichment exceeds that typical of accessible chromatin in the region. A genomic-background result alone should not be described as DEG-specific enrichment.

A weaker q value after changing the gene set does not, by itself, prove that the two sets differ; set size, composition, annotation, and power also change. Enrichment does not demonstrate TF occupancy or identify a unique AP-1 family member. Near-threshold results should be checked with a larger background when compute capacity is available.

## Footprinting: PR/UR order verified

![AP1_footprinting_direction_audit.png](plots/AP1_footprinting_direction_audit.png)

| Evidence checked | Outcome |
| --- | --- |
| 12 region/condition/library barcode files | Exact set matches to the saved cell metadata |
| 4 pooled BAM read-group sets | PR: animals 02, 82, 91; UR: 90, 93, 95 in both regions |
| 4 ATACorrect + 4 FootprintScores commands | Input and output condition labels agree |
| 2 BINDetect commands and comparison table | UR signal first, PR signal second in both regions |
| 1,682 original motif change scores | All match the recovered BH-corrected tables |

TOBIAS defines a negative condition1_condition2_change score as higher inferred binding in condition2. Thus the original U_R_P_R_change < 0 favors PR. The plotting transformation is -U_R_P_R_change in both regions, so positive plotted values favor PR. No BLA/pPC-specific sign reversal was found. TOBIAS BINDetect documentation.

The corrected selected AP-1-containing cluster has 17 BLA entries, all PR-higher, and four pPC entries, all UR-higher. This cluster also contains BNC2 or CREB3L4 and is not exclusively AP-1. Different motif IDs for the same named factor can yield different pPC directions; the figure therefore compares identical IDs across regions. Avoid a blanket claim that every AP-1 motif changes in the opposite direction.

This is a provenance and direction audit, not a rerun of footprint calling or proof of wet-lab sample identity. The BAMs pool all VGLUT1 cells by condition rather than separating Fos classes, and BINDetect significance is not an animal-level test. Prefer the recovered BH-corrected tables over the older raw-P plotting script.

## How to use the results in the revision

### Coordination response

"We compared RNA expression and chromatin accessibility using matched contrasts within each region, with animals as the replication unit. We also summarized accessibility at peaks assigned to upregulated, downregulated, and nonsignificant genes. These analyses did not demonstrate a consistent directional correspondence between expression and accessibility. Sparse Fos-positive sampling and limited replication constrain this interpretation."

### Motif response

Report the exact all-DEG and GO-subset definitions, target counts, and background-specific results on page 6. Use "extends beyond the GO-selected subset under the genomic-background analysis" only where that result is significant. If the accessible-background test is not significant, state this explicitly. Do not claim a direct GO-versus-all-DEG difference from their separate q values.

### Footprinting response

"We audited barcode assignments, pooled BAM metadata, ATACorrect and FootprintScores commands, and the BINDetect condition order. UR precedes PR in both regional comparisons, and the same sign conversion is applied to both plots. We found no computational condition reversal. Opposite directions among the selected AP-1-family motifs remain in the recovered pooled analysis, with the limitations of inferred occupancy and pooled-condition testing."

### Files and reproducibility

| Location under results/reviewer_revision_20261108/ | Contents |
| --- | --- |
| analysis_summary.tsv; tables/ | DEG/DAR results, category averages, joins and descriptive comparisons |
| plots/ | PDF and PNG accessibility, motif and footprinting figures |
| motifs/AP1_summary.tsv; motifs/homer_10k/ | All background/gene-set comparisons and complete HOMER outputs |
| footprinting/; qc/ | Barcode and label audit, original scores, sample support and checks |
| inputs/; logs/; sessionInfo.txt | Input hashes, model objects, recovered HOMER source, execution logs and versions |

Scripts are in scripts/: run_reviewer_rna_atac.R, summarize_reviewer_coordination.R, check_reviewer_atac_normalization.R, plot_reviewer_accessibility.R, run_reviewer_homer_local.py, summarize_reviewer_motifs.R, collect_reviewer_remote_evidence.py, audit_reviewer_footprinting.py, and extract_reviewer_motif_sequences.py. The local HOMER runner expects the recovered installation at /private/tmp/soc_homer_20261108; its archived source and build manifest are retained.

Methods references: edgeR reference manual (models and TMMwsp); TOBIAS BINDetect (score direction and interpretation). Installed analysis versions are recorded separately; the online manual may describe a newer release.

Boundaries: No manuscript edits, new wet-lab validation, genome-wide footprint rerun, or direct region-by-condition interaction test was performed. Non-DEGs are not expression-matched controls; peak assignments are proximity based. The historical DEG-list discrepancy and sparse Fos+ support remain unresolved. All motif findings are conditional on the stated gene sets and sampled controls.

References: [edgeR manual](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf), [TOBIAS BINDetect](https://github.com/loosolab/TOBIAS/wiki/BINDetect).
