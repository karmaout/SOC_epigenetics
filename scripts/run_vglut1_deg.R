#!/usr/bin/env Rscript
# Run from the project root. The optional argument overrides the output directory.
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "results/VGLUT1_DEG"
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
dar <- "results/VGLUT1_DAR"
dar_summary <- fread(file.path(dar, "DAR_summary.tsv"))

run_region <- function(reg) {
  region_name <- if (reg == "PC") "pPC" else reg
  rds <- file.path("data/rds", paste0(reg, "_VGLUT1.rds"))
  obj <- readRDS(rds)
  raw <- GetAssayData(obj, assay = "RNA", layer = "counts")
  md <- obj[[]]
  qc <- fread(file.path(dar, "qc", paste0(reg, "_sample_summary.tsv")))
  stopifnot(identical(colnames(raw), rownames(md)), all(md$VGLUT1_flag),
            !anyDuplicated(rownames(raw)), !anyDuplicated(qc$library_id),
            setequal(qc$library_id, md$library_id), all(table(qc$behavior_group) == 3L))
  idx <- match(md$library_id, qc$library_id)
  stopifnot(all(md$behavior_group == qc$behavior_group[idx]),
            all(tabulate(idx, nrow(qc)) == qc$n_cells),
            all(Matrix::colSums(raw) == md$nCount_RNA),
            all(as.numeric(rowsum(md$nCount_ATAC, idx, reorder = TRUE)) == qc$total_atac_counts))
  membership <- sparseMatrix(i = seq_len(ncol(raw)), j = idx, x = 1,
                             dims = c(ncol(raw), nrow(qc)), dimnames = list(colnames(raw), qc$library_id))
  counts <- as.matrix(raw %*% membership)
  qc[, raw_RNA_counts := colSums(counts)]
  stopifnot(sum(counts) == sum(raw), all(qc$raw_RNA_counts > 0), all(counts == floor(counts)))
  rm(obj, raw, md, membership)

  summaries <- list()
  libraries <- list()
  hits <- list()
  for (phase in c("acquisition", "retrieval")) {
    ref <- dar_summary[region == reg & contrast == phase]
    stopifnot(nrow(ref) == 1L)
    groups <- c(ref$numerator, ref$denominator)
    comp <- paste(gsub("_", "", groups, fixed = TRUE), collapse = " vs ")
    sample <- copy(qc[behavior_group %in% groups])
    group <- factor(sample$behavior_group, levels = groups)
    stopifnot(all(table(group) == c(ref$n_libraries_numerator, ref$n_libraries_denominator)),
              nrow(sample) == 6L)
    y <- DGEList(counts = counts[, sample$library_id, drop = FALSE], group = group)
    keep <- filterByExpr(y, group = group, min.count = 10, min.total.count = 15)
    y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
    design <- model.matrix(~ 0 + group)
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
    test <- glmQLFTest(fit, contrast = c(1, -1))
    t <- as.data.table(topTags(test, n = Inf, sort.by = "none", adjust.method = "BH")$table, keep.rownames = "gene")
    stopifnot(identical(t$gene, rownames(y)), nrow(t) == sum(keep),
              all(is.finite(as.matrix(t[, .(logFC, logCPM, F, PValue, FDR)]))),
              isTRUE(all.equal(t$FDR, p.adjust(t$PValue, "BH"), tolerance = 1e-12)))
    normalized <- cpm(y, log = FALSE)
    t[, `:=`(region = region_name, contrast = comp,
            mean_CPM_paired = rowMeans(normalized[, group == groups[1], drop = FALSE]),
            mean_CPM_unpaired = rowMeans(normalized[, group == groups[2], drop = FALSE]),
            DEG_status = fcase(FDR < .05 & logFC >= .5, "Up",
                               FDR < .05 & logFC <= -.5, "Down", default = "Not DEG"))]
    setcolorder(t, c("region", "contrast", "gene", "logFC", "logCPM", "F", "PValue", "FDR",
                     "mean_CPM_paired", "mean_CPM_unpaired", "DEG_status"))
    setorder(t, FDR, PValue, gene)
    stem <- paste(region_name, gsub(" ", "_", comp, fixed = TRUE), sep = "_")
    fwrite(t, file.path(out, "tables", paste0(stem, ".tsv")), sep = "\t")
    hits[[phase]] <- t[DEG_status != "Not DEG"]
    summaries[[phase]] <- data.table(region = region_name, contrast = comp, phase = phase,
        animals_paired = sum(group == groups[1]), animals_unpaired = sum(group == groups[2]),
        nuclei_paired = sum(sample$n_cells[group == groups[1]]), nuclei_unpaired = sum(sample$n_cells[group == groups[2]]),
        genes_before_filter = nrow(counts), genes_tested = nrow(t), up = sum(t$DEG_status == "Up"),
        down = sum(t$DEG_status == "Down"), FDR_below_0.05 = sum(t$FDR < .05), min_FDR = min(t$FDR))
    sample[, `:=`(region = region_name, contrast = comp, TMM_factor = y$samples$norm.factors,
                 filtered_RNA_library_size = y$samples$lib.size,
                 effective_RNA_library_size = y$samples$lib.size * y$samples$norm.factors)]
    libraries[[phase]] <- sample[, .(region, contrast, library_id, behavior_group, n_cells,
                                      raw_RNA_counts, filtered_RNA_library_size, TMM_factor, effective_RNA_library_size)]
    message(sprintf("%s  %s   %d genes tested, %d up and %d down", region_name, comp, nrow(t),
                    summaries[[phase]]$up, summaries[[phase]]$down))
  }
  list(summary = rbindlist(summaries), libraries = rbindlist(libraries), hits = rbindlist(hits))
}

results <- lapply(c("BLA", "PC"), run_region)
summary <- rbindlist(lapply(results, `[[`, "summary"))
libraries <- rbindlist(lapply(results, `[[`, "libraries"))
hits <- rbindlist(lapply(results, `[[`, "hits"))
stopifnot(nrow(summary) == 4L, nrow(libraries) == 24L, nrow(hits) == sum(summary$up + summary$down),
          all(summary$up + summary$down <= summary$FDR_below_0.05))
fwrite(hits, file.path(out, "tables", "significant_DEGs.tsv"), sep = "\t")
fwrite(summary, file.path(out, "DEG_summary.tsv"), sep = "\t")
fwrite(libraries, file.path(out, "animal_libraries.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
