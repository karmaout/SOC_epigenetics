# Chromatin accessibility at the Fam111a locus in VGLUT1 neurons

The three genome-wide significant acquisition peaks were more accessible in PA than UA. The BLA peaks overlap the Fam111a transcription start site (log₂ fold change +1.57, FDR 7.12 × 10⁻⁶) and a distal intergenic interval (+1.41, FDR 0.0373). The posterior piriform cortex (pPC) peak is in the downstream promoter (+1.98, FDR 0.00138). All retrieval comparisons for these intervals had FDR > 0.05. [Vector PDF](Fam111a_promoter_accessibility.pdf) · [300-dpi PNG](Fam111a_promoter_accessibility.png)

The BLA distal peak spans chr1:209,659,690–209,660,575, or +18.74 to +19.62 kb from the Fam111a transcription start site. The overlapping pPC peak spans chr1:209,659,718–209,660,592 (PA vs UA log₂ fold change +1.45, FDR 0.0782). Signac identifies Fam111a as the nearest gene in the acquisition tables. ChIPseeker classifies these peaks as distal intergenic and associates them with Glyatl1. Their regulatory target remains undetermined. [Peak statistics and ChIPseeker annotations](peak_statistics.tsv) · [Acquisition DAR annotations](../../tables/Fam111a_acquisition_ATAC.tsv)

## Reading the figure

Separate 300-dpi images are available for [Panel A, ATAC insertion profiles](Fam111a_panel_A_ATAC_insertion_profiles.png) and [Panel B, accessibility by animal](Fam111a_panel_B_accessibility_by_animal.png).

**Panel A** shows ATAC insertions in consecutive 100-bp bins across two 5-kb windows per region. The promoter window spans −2 to +3 kb and the distal window spans +17 to +22 kb from the transcription start site of positive-strand transcript ENSRNOT00000016152 at chr1:209,640,953 (mRatBN7.2). Each line gives the arithmetic mean of three individually normalized animals. Gold shading marks peaks that reached genome-wide FDR < 0.05 and absolute log₂ fold change ≥ 0.5 for the displayed phase. Gray shading marks other called intervals. Significance applies to the full peak. [Animal-level insertion profiles](animal_insertion_profiles.tsv)

**Panel B** shows both promoter peaks and the distal intergenic peak in all four groups for each region. Each square represents one animal, and each short horizontal bar gives the group mean. The brackets report the original edgeR genome-wide FDR for PA versus UA or PR versus UR. The original analyses tested acquisition and retrieval separately. [Animal-level peak counts and CPM](animal_peak_accessibility.tsv) · [Peak coordinates, fold changes and FDR](peak_statistics.tsv)

## Counts and normalization

Raw peak counts and VGLUT1 barcodes came from the two regional Seurat RDS files. For display, each region uses one set of TMM effective library sizes across its 12 animal libraries. Peaks were filtered with edgeR `filterByExpr` using the four condition groups, a minimum count of 10 and a minimum total count of 15. CPM equals one million times the animal's count divided by its effective ATAC library size. Both panels use this denominator. The displayed FDR values come from the original phase-specific fits. [Original DAR analysis](../../../results/VGLUT1_DAR/README.md)

The public BLA and pPC fragment files supplied the insertion profiles. Each unique barcode-matched fragment contributed its two adjusted cut boundaries once. Profiles used fragments up to 10 kb and tallied sites in 100-bp bins without smoothing. The preparation script retrieves checksum-verified BGZF blocks covering both windows and their flanking fragments. All six regional peak intervals reproduced the original RDS counts at the individual-barcode level and in all 72 animal-by-peak measurements. The peak intervals used in this check follow the original half-open Cell Ranger peak coordinates. [GEO GSE280826](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280826) · [Cell Ranger ARC fragment format](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/outputs/fragments-file)

## Reproduce

Run from the project root. The second command redraws the combined PDF and PNG and the two individual panel PNGs from the saved tables.

```sh
Rscript scripts/prepare_fam111a_promoter.R
Rscript scripts/plot_fam111a_promoter.R
```
