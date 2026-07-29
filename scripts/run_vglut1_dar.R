#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(readr)
})

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) {
  stop(
    "Usage: Rscript scripts/run_vglut1_dar.R ",
    "BLA_VGLUT1.rds PC_VGLUT1.rds output_directory [all|fos_positive]"
  )
}

inputs <- c(BLA = normalizePath(args[[1]], mustWork = TRUE),
            PC = normalizePath(args[[2]], mustWork = TRUE))
out_dir <- args[[3]]
cell_mode <- if (length(args) == 4L) args[[4]] else "all"
if (!cell_mode %in% c("all", "fos_positive")) {
  stop("cell mode must be 'all' or 'fos_positive'")
}
cell_label <- if (cell_mode == "fos_positive") "Fos+ VGLUT1" else "VGLUT1"
filter_min_count <- if (cell_mode == "fos_positive") 3 else 10
filter_min_total_count <- if (cell_mode == "fos_positive") 10 else 15
tables_dir <- file.path(out_dir, "tables")
plots_dir <- file.path(out_dir, "plots")
qc_dir <- file.path(out_dir, "qc")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.05
lfc_cutoff <- 0.5
contrasts <- list(
  acquisition = c(numerator = "P_A", denominator = "U_A"),
  retrieval = c(numerator = "P_R", denominator = "U_R")
)
region_labels <- c(BLA = "BLA", PC = "Piriform cortex")

peak_annotation <- function(obj, peak_ids) {
  out <- data.frame(
    peak = peak_ids,
    nearest_gene = NA_character_,
    distance_to_gene = NA_real_
  )
  if (!length(peak_ids)) return(out)

  closest <- tryCatch(
    suppressWarnings(Signac::ClosestFeature(obj, regions = peak_ids)),
    error = function(e) {
      warning("ClosestFeature failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(closest) || !nrow(closest)) return(out)

  gene_col <- intersect(c("gene_name", "gene", "symbol"), colnames(closest))[1]
  dist_col <- intersect(c("distance", "distance_to_tss"), colnames(closest))[1]
  query_col <- intersect(c("query_region", "region", "peak"), colnames(closest))[1]
  if (is.na(query_col)) query_col <- colnames(closest)[1]

  m <- match(out$peak, closest[[query_col]])
  if (!is.na(gene_col)) out$nearest_gene <- closest[[gene_col]][m]
  if (!is.na(dist_col)) out$distance_to_gene <- as.numeric(closest[[dist_col]][m])
  out
}

make_volcano <- function(tab, region, contrast_name, numerator, denominator,
                         n_numerator, n_denominator) {
  tab$plot_y <- pmin(-log10(pmax(tab$FDR, .Machine$double.xmin)), 50)
  tab$status <- "Not significant"
  tab$status[tab$FDR < fdr_cutoff & tab$logFC >= lfc_cutoff] <- paste0("Higher in ", numerator)
  tab$status[tab$FDR < fdr_cutoff & tab$logFC <= -lfc_cutoff] <- paste0("Higher in ", denominator)
  tab$status <- factor(
    tab$status,
    levels = c(paste0("Higher in ", denominator), "Not significant", paste0("Higher in ", numerator))
  )

  candidates <- tab[tab$status != "Not significant", , drop = FALSE]
  if (nrow(candidates)) {
    candidates <- candidates[order(candidates$FDR, -abs(candidates$logFC)), , drop = FALSE]
    labels <- head(candidates, 12L)
  } else {
    labels <- head(tab[order(tab$PValue, -abs(tab$logFC)), , drop = FALSE], 8L)
  }
  labels$label <- ifelse(
    !is.na(labels$nearest_gene) & nzchar(labels$nearest_gene),
    labels$nearest_gene,
    labels$peak
  )
  y_max <- max(1.5, max(tab$plot_y, na.rm = TRUE) * 1.12)

  cols <- c(
    setNames("#2C7BB6", paste0("Higher in ", denominator)),
    "Not significant" = "grey76",
    setNames("#D7191C", paste0("Higher in ", numerator))
  )

  ggplot(tab, aes(logFC, plot_y, colour = status)) +
    geom_point(size = 0.7, alpha = 0.65) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", colour = "grey45") +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", colour = "grey45") +
    ggrepel::geom_text_repel(
      data = labels,
      aes(label = label),
      size = 2.8,
      colour = "black",
      min.segment.length = 0,
      max.overlaps = Inf,
      box.padding = 0.35,
      seed = 20260723
    ) +
    scale_colour_manual(values = cols, drop = FALSE) +
    labs(
      title = paste(region_labels[[region]], contrast_name),
      subtitle = paste0(
        numerator, " vs ", denominator,
        " (", n_numerator, " vs ", n_denominator,
        " libraries; pseudobulk edgeR QL)"
      ),
      x = paste0("log2 fold change (", numerator, " - ", denominator, ")"),
      y = expression(-log[10]("FDR")),
      colour = NULL
    ) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.text = element_text(size = 8)
    )
}

run_region <- function(region, path) {
  message("Loading ", region, ": ", path)
  obj <- readRDS(path)
  required_md <- c("behavior_group", "library_id")
  if (!all(required_md %in% colnames(obj[[]]))) {
    stop(region, " is missing metadata: ",
         paste(setdiff(required_md, colnames(obj[[]])), collapse = ", "))
  }
  if (!"ATAC" %in% Assays(obj)) stop(region, " has no ATAC assay")

  md <- obj[[]]
  if (cell_mode == "fos_positive") {
    if (!"IEG1" %in% colnames(md)) stop(region, " is missing IEG1 metadata")
    fos_keep <- !is.na(md$IEG1) & md$IEG1 > 0
    if (!any(fos_keep)) stop(region, " has no cells with IEG1 > 0")
    total_md <- md
    obj <- subset(obj, cells = rownames(md)[fos_keep])
    md <- obj[[]]
  } else {
    total_md <- md
  }
  lib_condition_n <- aggregate(
    behavior_group ~ library_id,
    data = md,
    FUN = function(x) length(unique(x))
  )
  if (any(lib_condition_n$behavior_group != 1L)) {
    stop("Each library_id must map to exactly one behavior_group")
  }

  sample_info_all <- unique(total_md[, c("library_id", "behavior_group"), drop = FALSE])
  sample_info_all$n_total_vglut1 <- as.integer(
    table(total_md$library_id)[sample_info_all$library_id]
  )
  selected_counts <- table(md$library_id)
  sample_info_all$n_selected_cells <- as.integer(selected_counts[sample_info_all$library_id])
  sample_info_all$n_selected_cells[is.na(sample_info_all$n_selected_cells)] <- 0L
  sample_info <- sample_info_all[sample_info_all$n_selected_cells > 0L, , drop = FALSE]
  sample_info <- sample_info[order(sample_info$behavior_group, sample_info$library_id), ]

  counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
  libraries <- sample_info$library_id
  design_cells <- sparseMatrix(
    i = seq_len(ncol(counts)),
    j = match(md$library_id, libraries),
    x = 1,
    dims = c(ncol(counts), length(libraries)),
    dimnames = list(colnames(counts), libraries)
  )
  pseudobulk <- counts %*% design_cells
  pseudobulk <- as.matrix(pseudobulk)
  storage.mode(pseudobulk) <- "integer"
  sample_info$total_selected_atac_counts <- as.numeric(colSums(pseudobulk))
  qc_info <- merge(
    sample_info_all,
    sample_info[, c("library_id", "total_selected_atac_counts"), drop = FALSE],
    by = "library_id", all.x = TRUE, sort = FALSE
  )
  qc_info$total_selected_atac_counts[is.na(qc_info$total_selected_atac_counts)] <- 0
  qc_info <- qc_info[order(qc_info$behavior_group, qc_info$library_id), ]
  write_tsv(qc_info, file.path(qc_dir, paste0(region, "_sample_summary.tsv")))

  result_tables <- list()
  result_plots <- list()
  summary_rows <- list()

  for (contrast_name in names(contrasts)) {
    contrast <- contrasts[[contrast_name]]
    wanted <- unname(contrast)
    keep_samples <- sample_info$behavior_group %in% wanted
    sub_info <- sample_info[keep_samples, , drop = FALSE]
    sub_counts <- pseudobulk[, sub_info$library_id, drop = FALSE]
    group <- factor(sub_info$behavior_group, levels = wanted)

    group_n <- table(group)
    if (any(group_n < 2L)) {
      stop(region, " ", contrast_name, " has fewer than two libraries in a group")
    }

    dge <- DGEList(counts = sub_counts, group = group)
    keep_peaks <- filterByExpr(
      dge,
      group = group,
      min.count = filter_min_count,
      min.total.count = filter_min_total_count
    )
    dge <- dge[keep_peaks, , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge, method = "TMM")
    design <- model.matrix(~ 0 + group)
    colnames(design) <- levels(group)
    dge <- estimateDisp(dge, design, robust = TRUE)
    fit <- glmQLFit(dge, design, robust = TRUE)
    contrast_vector <- rep(0, ncol(design))
    names(contrast_vector) <- colnames(design)
    contrast_vector[contrast[["numerator"]]] <- 1
    contrast_vector[contrast[["denominator"]]] <- -1
    test <- glmQLFTest(fit, contrast = contrast_vector)

    tab <- topTags(test, n = Inf, sort.by = "none")$table
    tab$peak <- rownames(tab)
    tab <- tab[, c("peak", setdiff(colnames(tab), "peak"))]

    candidate_ids <- unique(c(
      head(tab$peak[order(tab$FDR, -abs(tab$logFC))], 100L),
      tab$peak[tab$FDR < fdr_cutoff & abs(tab$logFC) >= lfc_cutoff]
    ))
    candidate_ids <- head(candidate_ids, 1000L)
    ann <- peak_annotation(obj, candidate_ids)
    tab$nearest_gene <- ann$nearest_gene[match(tab$peak, ann$peak)]
    tab$distance_to_gene <- ann$distance_to_gene[match(tab$peak, ann$peak)]

    tab$region <- region
    tab$contrast <- contrast_name
    tab$numerator <- contrast[["numerator"]]
    tab$denominator <- contrast[["denominator"]]
    tab <- tab[, c(
      "region", "contrast", "numerator", "denominator", "peak",
      "nearest_gene", "distance_to_gene", "logFC", "logCPM", "F", "PValue", "FDR"
    )]

    output_table <- file.path(tables_dir, paste0(region, "_", contrast_name, "_DAR.tsv"))
    write_tsv(tab, output_table)
    result_tables[[contrast_name]] <- tab

    p <- make_volcano(
      tab, region, contrast_name,
      contrast[["numerator"]], contrast[["denominator"]],
      unname(group_n[contrast[["numerator"]]]),
      unname(group_n[contrast[["denominator"]]])
    )
    result_plots[[contrast_name]] <- p
    ggsave(
      file.path(plots_dir, paste0(region, "_", contrast_name, "_volcano.png")),
      p, width = 7.5, height = 6, dpi = 300, bg = "white"
    )
    ggsave(
      file.path(plots_dir, paste0(region, "_", contrast_name, "_volcano.pdf")),
      p, width = 7.5, height = 6, device = grDevices::pdf
    )

    summary_rows[[contrast_name]] <- data.frame(
      region = region,
      contrast = contrast_name,
      numerator = contrast[["numerator"]],
      denominator = contrast[["denominator"]],
      n_libraries_numerator = unname(group_n[contrast[["numerator"]]]),
      n_libraries_denominator = unname(group_n[contrast[["denominator"]]]),
      n_peaks_total = nrow(pseudobulk),
      n_peaks_tested = nrow(tab),
      filter_min_count = filter_min_count,
      filter_min_total_count = filter_min_total_count,
      n_higher_numerator = sum(tab$FDR < fdr_cutoff & tab$logFC >= lfc_cutoff),
      n_higher_denominator = sum(tab$FDR < fdr_cutoff & tab$logFC <= -lfc_cutoff),
      n_fdr_significant = sum(tab$FDR < fdr_cutoff),
      stringsAsFactors = FALSE
    )
  }

  rm(counts, pseudobulk, design_cells, obj)
  gc()
  list(
    tables = result_tables,
    plots = result_plots,
    summary = do.call(rbind, summary_rows)
  )
}

all_results <- lapply(names(inputs), function(region) run_region(region, inputs[[region]]))
names(all_results) <- names(inputs)

summary_table <- do.call(rbind, lapply(all_results, `[[`, "summary"))
write_tsv(summary_table, file.path(out_dir, "DAR_summary.tsv"))

combined <- (
  all_results$BLA$plots$acquisition + all_results$BLA$plots$retrieval
) / (
  all_results$PC$plots$acquisition + all_results$PC$plots$retrieval
) +
  plot_annotation(
    title = paste0("Differential chromatin accessibility in ", cell_label, " neurons"),
    subtitle = paste0(
      "Significant: FDR < ", fdr_cutoff,
      " and |log2FC| >= ", lfc_cutoff
    )
  )

ggsave(
  file.path(plots_dir, "VGLUT1_DAR_volcano_grid.png"),
  combined, width = 15, height = 12, dpi = 300, bg = "white"
)
ggsave(
  file.path(plots_dir, "VGLUT1_DAR_volcano_grid.pdf"),
  combined, width = 15, height = 12, device = grDevices::pdf
)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
saveRDS(
  list(
    inputs = inputs,
    thresholds = list(FDR = fdr_cutoff, absolute_log2FC = lfc_cutoff),
    contrasts = contrasts,
    cell_mode = cell_mode,
    fos_positive_definition = if (cell_mode == "fos_positive") "IEG1 > 0" else NULL,
    peak_filter = list(
      min_count = filter_min_count,
      min_total_count = filter_min_total_count
    ),
    summary = summary_table
  ),
  file.path(out_dir, "analysis_manifest.rds")
)

message("DAR analysis complete: ", normalizePath(out_dir))
