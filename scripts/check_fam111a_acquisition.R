# Check Fam111a RNA and the genomic annotations of the reported acquisition DARs.
# Run from the project root with Rscript scripts/check_fam111a_acquisition.R
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
})

check_region <- function(region) {
  obj <- readRDS(file.path("data", "rds", paste0(region, "_VGLUT1.rds")))
  raw <- GetAssayData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]
  stopifnot(identical(colnames(raw), rownames(meta)), all(meta$VGLUT1_flag))
  cells <- meta$behavior_group %in% c("P_A", "U_A")
  meta <- meta[cells, , drop = FALSE]
  raw <- raw[, cells, drop = FALSE]
  qc <- read.delim(file.path("results", "VGLUT1_DAR", "qc", paste0(region, "_sample_summary.tsv")))
  qc <- qc[qc$behavior_group %in% c("P_A", "U_A"), ]
  sample_index <- match(meta$library_id, qc$library_id)
  stopifnot(!anyNA(sample_index), !anyDuplicated(qc$library_id),
            all(meta$behavior_group == qc$behavior_group[sample_index]),
            all(tabulate(sample_index, nrow(qc)) == qc$n_cells))
  membership <- sparseMatrix(i = seq_len(ncol(raw)), j = sample_index, x = 1,
                             dims = c(ncol(raw), nrow(qc)))
  counts <- as.matrix(raw %*% membership)
  colnames(counts) <- qc$library_id
  stopifnot(sum(counts) == sum(raw), "Fam111a" %in% rownames(counts))
  group <- factor(qc$behavior_group, levels = c("U_A", "P_A"))
  stopifnot(all(table(group) == 3L))
  design <- model.matrix(~ group)
  y <- DGEList(counts)
  keep <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = "groupP_A")
  # Adjust across all tested genes before extracting the single gene.
  results <- topTags(test, n = Inf, sort.by = "none")$table
  index <- match("Fam111a", rownames(results))
  hit <- results[index, , drop = FALSE]
  status <- if (is.na(index)) "Filtered" else if (hit$FDR < 0.05 && abs(hit$logFC) >= 0.5) "DEG" else "Non-DEG"
  data.frame(region = if (region == "PC") "pPC" else region, gene = "Fam111a",
             population = "All VGLUT1", contrast = "P_A vs U_A",
             animals_PA = sum(group == "P_A"), animals_UA = sum(group == "U_A"),
             genes_tested = nrow(results), RNA_log2FC = hit$logFC,
             RNA_P_value = hit$PValue, RNA_BH_FDR = hit$FDR, status = status)
}

annotate_dars <- function(region) {
  peaks <- read.delim(file.path("results", "VGLUT1_DAR", "tables", paste0(region, "_acquisition_DAR.tsv")))
  peaks <- subset(peaks, nearest_gene == "Fam111a" & FDR < 0.05 & abs(logFC) >= 0.5)
  mapping <- read.delim(file.path("results", "reviewer_revision_20261108", "tables",
                                  paste0(region, "_peak_gene_mapping.tsv")))
  stopifnot(!anyDuplicated(mapping$peak_id))
  anno <- mapping[match(peaks$peak, mapping$peak_id), ]
  stopifnot(identical(peaks$peak, anno$peak_id))
  data.frame(region = sub("^PC$", "pPC", peaks$region), numerator = peaks$numerator,
             denominator = peaks$denominator, peak_mRatBN7_2_1based = peaks$peak,
             ATAC_log2FC = peaks$logFC, ATAC_BH_FDR = peaks$FDR,
             Signac_nearest_gene = peaks$nearest_gene, Signac_distance_to_feature_bp = peaks$distance_to_gene,
             ChIPseeker_annotation = anno$annotation, ChIPseeker_gene = anno$SYMBOL,
             ChIPseeker_distance_to_TSS_bp = anno$distanceToTSS)
}

regions <- c("BLA", "PC")
rna <- do.call(rbind, lapply(regions, check_region))
atac <- do.call(rbind, lapply(regions, annotate_dars))
write.table(rna, "reports/tables/Fam111a_acquisition_RNA.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(atac, "reports/tables/Fam111a_acquisition_ATAC.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
