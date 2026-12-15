# Manuscript bZIP/AP-1 motif tables

The six tables use the motif lists, logos and seven-column layout in the archived submission. BLA has 11 models and pPC has 14. Each table orders the current HOMER results by increasing reported q value. Tied q values follow the original HOMER rank for that run. The displayed rank is the row position within the regional manuscript list.

Each table is available as a PDF or 300-dpi PNG for manuscript insertion. The combined PDF identifies the comparisons through its bookmarks and page labels. Each workbook tab names its comparison. [Combined PDF](HOMER_motif_tables.pdf) · [Editable workbook](HOMER_motif_tables.xlsx) · [Individual tables](individual_tables/)

The original submission tables report enrichment for learning-related GO peaks against HOMER’s genomic background. Those tables and their HTML and PNG copies are archived with the manuscript locally.

| PDF page | Region | Target set | Background | Targets retained / input | Background retained |
| --- | --- | --- | --- | --- | --- |
| 1 | BLA | All VGLUT1 ATAC peaks | Genomic | 106,444 / 106,444 | 97,925 |
| 2 | pPC | All VGLUT1 ATAC peaks | Genomic | 109,395 / 109,395 | 97,925 |
| 3 | BLA | All DEG-linked peaks | Genomic | 81 / 81 | 9,396 |
| 4 | pPC | All DEG-linked peaks | Genomic | 4,167 / 4,199 | 9,981 |
| 5 | BLA | All DEG-linked peaks | Other accessible peaks | 81 / 81 | 9,865 |
| 6 | pPC | All DEG-linked peaks | Other accessible peaks | 4,199 / 4,199 | 9,598 |

The archived BLA table contains Fra2, AP-1, Atf3, Fos, Fosl2, JunB, Fra1, BATF, Jun-AP1, Atf2 and Bach2. The pPC table contains the same 11 models plus TGA5, Atf1 and Atf7. The original tables describe this as a bZIP/AP-1 focus. The pPC list includes the Arabidopsis TGA5 bZIP model. [NCBI TGA5 record](https://www.ncbi.nlm.nih.gov/gene/830587)

## Data and methods

The all-peak comparisons use each region’s complete VGLUT1 peak set. The DEG-linked comparisons use peaks assigned to the six BLA or 450 pPC animal-level RNA DEGs from Fos+ versus Fos− within PR. Genomic controls test enrichment against genomic sequences. Accessible-peak controls test enrichment relative to other accessible sequences in the same region. The target and background counts above use sequence counts after GC filtering. [All-peak analysis](../../../results/all_peaks_motifs_20261108/REPORT.md) · [DEG-linked and GO analyses](../../../results/reviewer_revision_20261108/REPORT.md)

The displayed P values, q values and percentages come directly from the corresponding current HOMER v5.1 run. Each run tested 1,049 known motif models in 201-bp peak-centered windows. Background percentages use HOMER sequence weights. The submission’s column heading `q-value (Benjamini)` denotes the adjustment reported by HOMER. Values printed as `0.0000` are shown as `<0.00005`. The workbook retains very small P values as text and provides numerical log P values in `Full results`.

`Full results` contains all 6,294 tests. The illustrated sheets link the motif names and statistics to their source cells. The selected-row TSV includes both the original HOMER rank (`rank`) and the rank in the illustrated table (`display_rank`). `manuscript_list_rank` gives the model’s position in the archived regional table. The older `manuscript_model` flag identifies the three Figure 5A examples. [75 illustrated rows](source_tables/selected_motifs.tsv) · [All motif tests](source_tables/all_motifs.tsv) · [Existing all-DEG versus GO comparison](../../figures/reviewer_core_20261116/03_all_DEGs_vs_GO_motifs/F08_AP1_motif_comparison.pdf)

## Verification and rebuild

All 25 historical manuscript entries were checked against the regional historical HOMER tables using full model identities and all four statistics. The archived logo letters, colors and transforms match the regional HOMER SVGs. The PDF tables use the original HTML rows and inline vector logos. The workbook uses the corresponding embedded PNG logos. The caption, ranking and exported statistics were checked for all six comparisons. [Verification record](qa/verification.json) · [Source hashes](qa/source_hashes.json) · [File manifest](artifact_manifest.json)

Regenerating the tables requires the local manuscript and its two HTML templates in `manuscript/source/`, the bundled runtime and an installed Chrome. Run these commands from the project root.

```sh
homer_runtime="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies"
homer_work=$(mktemp -d /tmp/soc_homer_tables.XXXXXX)
"$homer_runtime/python/bin/python" scripts/build_homer_style_tables.py prepare "$homer_work"
ln -s "$homer_runtime/node/node_modules" "$homer_work/node_modules"
ln -s "$PWD/scripts/build_homer_style_workbook.mjs" "$homer_work/build_homer_style_workbook.mjs"
"$homer_runtime/node/bin/node" --preserve-symlinks-main "$homer_work/build_homer_style_workbook.mjs" "$homer_work"
"$homer_runtime/python/bin/python" scripts/build_homer_style_tables.py pdf "$homer_work"
"$homer_runtime/python/bin/python" scripts/build_homer_style_tables.py verify "$homer_work"
```
