# Full-peak motif enrichment

## Motif enrichment across all peaks

Separate analyses of the complete BLA and pPC VGLUT1 ATAC peak universes. Every regional peak was included as a target, with no DEG, DAR, GO, Fos, or condition filter.

| Verified analysis scope | BLA | pPC |
| --- | --- | --- |
| Input peaks / targets retained | 106,444 / 106,444 | 109,395 / 109,395 |
| Shared genomic controls | 97,925 | 97,925 |
| Known motif models tested | 1,049 | 1,049 |
| AP-1-family models with HOMER q < 0.05 | 8 / 8 | 8 / 8 |

BLA: 8 of eight named AP-1/FOS/JUN models are enriched at HOMER q < 0.05. Across all eight models, target/control frequency ratios range from 2.30x to 3.85x.

pPC: 8 of eight named AP-1/FOS/JUN models are enriched at HOMER q < 0.05. Across all eight models, target/control frequency ratios range from 2.29x to 3.89x.

![AP1_all_peaks.png](plots/AP1_all_peaks.png)

Counts are audited from retained sequence IDs. This tests regional peak sequences against genomic controls; it does not test a PR/UR or Fos+/Fos- contrast, TF occupancy, or a difference between regions.

## Other enriched motif models

![top_vertebrate_motifs.png](plots/top_vertebrate_motifs.png)

| Region | Top motif model | Target | Control* | Fold | HOMER q |
| --- | --- | --- | --- | --- | --- |
| BLA | CTCF | 12.11% | 0.86% | 14.16x | <0.00005 |
| BLA | BORIS | 12.30% | 1.83% | 6.71x | <0.00005 |
| BLA | RFX | 4.76% | 0.46% | 10.35x | <0.00005 |
| BLA | Rfx2 | 5.06% | 0.57% | 8.90x | <0.00005 |
| BLA | X-box | 4.82% | 0.71% | 6.79x | <0.00005 |
| pPC | CTCF | 11.89% | 0.86% | 13.87x | <0.00005 |
| pPC | BORIS | 12.11% | 1.83% | 6.61x | <0.00005 |
| pPC | RFX | 4.08% | 0.46% | 8.81x | <0.00005 |
| pPC | Mef2b | 16.02% | 6.70% | 2.39x | <0.00005 |
| pPC | Rfx2 | 4.32% | 0.57% | 7.57x | <0.00005 |

BLA: 568 of 1,049 models have HOMER q < 0.05; 296 of 473 models represented in the vertebrate database meet that threshold. Counts refer to motif models, not independent transcription factors.

pPC: 606 of 1,049 models have HOMER q < 0.05; 313 of 473 models represented in the vertebrate database meet that threshold. Counts refer to motif models, not independent transcription factors.

*Control percentages use HOMER sequence weights. The displayed vertebrate subset does not change correction across all 1,049 models. The complete table retains every model, including nonvertebrate entries in the historical all-motifs collection.

## Relation to the DEG-linked analyses

The earlier 81-peak BLA result was the foreground linked to all six animal-level Fos+/Fos- DEGs within PR. It was not the complete BLA peak universe. The current run expands the foreground to every peak retained in the regional ATAC assays.

| Foreground / background | Region | Retained targets | AP-1 sig. / 8 | Best HOMER q |
| --- | --- | --- | --- | --- |
| All peaks / genomic | BLA | 106,444 | 8 | <0.00005 |
| All peaks / genomic | pPC | 109,395 | 8 | <0.00005 |
| All pseudobulk DEGs / genomic | BLA | 81 | 1 | 0.0133 |
| All pseudobulk DEGs / genomic | pPC | 4167 | 8 | <0.00005 |
| All pseudobulk DEGs / accessible | BLA | 81 | 0 | 1 |
| All pseudobulk DEGs / accessible | pPC | 4199 | 0 | 0.105 |
| Historical GO set / genomic | BLA | 324 | 7 | <0.00005 |
| Historical GO set / genomic | pPC | 375 | 7 | <0.00005 |
| Historical GO set / accessible | BLA | 325 | 0 | 1 |
| Historical GO set / accessible | pPC | 375 | 0 | 0.941 |

Target counts are after HOMER GC filtering. The earlier DEG/GO runs used 10,000-sequence control pools before overlap exclusion and GC filtering (for example, 4,167 of 4,199 pPC DEG-linked targets remained with genomic controls). The new all-peak runs use 97,925 common genomic controls and retain every target. Comparisons across rows are descriptive: different foreground sizes and control pools change power and the hypothesis tested.

### Interpretation for the manuscript

AP-1-family sequence enrichment is present in both complete regional peak universes relative to genomic controls. Therefore, an AP-1 result in a DEG-linked subset can reflect a broader property of accessible chromatin. The earlier DEG-linked tests against accessible-peak controls provide the more direct test of specificity to DEG-associated peaks; none of the eight AP-1 models passed HOMER q < 0.05 in those all-pseudobulk-DEG comparisons.

Do not describe the two regional enrichments as evidence of differential AP-1 activity or opposite learning-related binding. A formal between-group comparison is required for those claims. The footprinting direction audit remains a separate analysis.

## Methods, checks and reproducibility

### Sequence inputs and enrichment model

Peak identities were checked directly against the RDS ATAC assays (4,311 BLA and 9,241 pPC cells); every peak matched and none had zero total counts. Sequences were extracted from mRatBN7 using the preceding HOMER -size 200 convention: inclusive center +/- 100 bp, yielding 201 bases per peak. This includes every peak center, not every base of each variable-width peak.

A reproducible pool of 100,000 canonical-chromosome genomic windows was sampled with seed 20261108. Windows overlapping either regional target set were excluded, leaving the same 97,925 control windows for both regions. HOMER applied GC-bin weighting and 3-mer normalization separately for each region. All target weights remained one; every target and control sequence was retained.

HOMER 5.1 known-motif enrichment used findMotifs.pl with -fastaBg, -nomotif, -nogo, -b, -mset all, -nofacts and -keepFiles. The historical all-motifs database contains 1,049 matrix entries and 1,047 distinct names. The eight AP-1-family models were AP-1, Jun-AP1, Fos, Fosl2, Fra1, Fra2, JunB and JunD; related CRE/composite models are exported separately.

### Multiple testing and control precision

Primary summaries preserve the q values printed by the installed HOMER version for consistency with the preceding analyses. Its Statistics.pm implementation uses a forward cumulative maximum; a separate standard BH correction was recomputed stably from reported log P values and exported as q_BH_approx and log_q_BH_approx. The approximation reflects rounding of the reported log P. Printed HOMER q = 0 is displayed as q < 0.00005.

BLA control weights sum to 66,675.8; the Kish effective sequence count is 11,650. This diagnostic measures unequal weighting, not the denominator used by HOMER.

pPC control weights sum to 66,755.1; the Kish effective sequence count is 11,598. This diagnostic measures unequal weighting, not the denominator used by HOMER.

The genomic pool contains only six windows in the highest GC bin (>=80% GC), which receive large weights. High-GC motif estimates can be sensitive to this limited support. Enrichment is sequence-level and uses pooled peak universes; it does not provide animal-level replication or establish TF occupancy.

### Execution and saved outputs

HPC array 286616 was submitted with one region per task. The scheduler reported no suitable hosts while compute nodes were administratively closed or unavailable. The completed analyses therefore ran locally with four threads per region using the same input FASTAs and motif database; SHA256 hashes were verified against the HPC copies. Individual execution manifests and validation records accompany both runs.

Results are under results/all_peaks_motifs_20261108/: tables/all_known_motif_results.tsv contains all 2,098 regional tests; AP1_motif_results.tsv contains the 16 primary AP-1-family rows; region_summary.tsv and sequence_weight_QC.tsv provide counts and checks. Raw HOMER tables and HTML are in homer/BLA/ and homer/PC/. Original DEG-linked analyses and source RDS files were preserved.

Method reference: HOMER FASTA motif-enrichment documentation. Exact executable options, database identity, target retention and output checks are recorded from this run.
