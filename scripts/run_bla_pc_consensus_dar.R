#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(readr)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file)), "vglut1_volcano_style.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop(
    "Usage: Rscript scripts/run_bla_pc_consensus_dar.R ",
    "count_directory peak_provenance.tsv sample_metadata.tsv ",
    "BLA_VGLUT1.rds output_directory"
  )
}

count_dir <- normalizePath(args[[1]], mustWork = TRUE)
provenance_path <- normalizePath(args[[2]], mustWork = TRUE)
sample_metadata_path <- normalizePath(args[[3]], mustWork = TRUE)
bla_rds_path <- normalizePath(args[[4]], mustWork = TRUE)
out_dir <- args[[5]]

table_dir <- file.path(out_dir, "tables")
plot_dir <- file.path(out_dir, "plots")
qc_dir <- file.path(out_dir, "qc")
matrix_dir <- file.path(out_dir, "matrix")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(matrix_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.05
lfc_cutoff <- 0.5
filter_min_count <- 10
filter_min_total_count <- 15

message("Reading consensus provenance and sample metadata")
provenance <- read_tsv(provenance_path, show_col_types = FALSE)
sample_info <- read_tsv(sample_metadata_path, show_col_types = FALSE)
sample_info$animal_id <- sprintf("%02s", sample_info$animal_id)

required_sample_cols <- c(
  "region", "library_id", "animal_id", "behavior_group",
  "aggregate_suffix", "sample_key", "n_vglut1_cells"
)
if (!all(required_sample_cols %in% colnames(sample_info))) {
  stop("Sample metadata is missing required columns")
}
if (nrow(sample_info) != 24L || anyDuplicated(sample_info$sample_key)) {
  stop("Expected 24 unique samples")
}
if (!all(table(sample_info$animal_id) == 2L)) {
  stop("Each animal must have exactly two region samples")
}
if (!all(table(sample_info$animal_id, sample_info$region) == 1L)) {
  stop("Each animal must have exactly one sample per region")
}
if (!all(tapply(
  sample_info$behavior_group,
  sample_info$animal_id,
  function(x) length(unique(x))
) == 1L)) {
  stop("BLA and PC behavior groups do not agree within animal")
}

sample_info <- sample_info[
  order(sample_info$animal_id, factor(sample_info$region, c("PC", "BLA"))),
  ,
  drop = FALSE
]

message("Reading remote consensus counts")
counts <- matrix(
  0L,
  nrow = nrow(provenance),
  ncol = nrow(sample_info),
  dimnames = list(provenance$peak_id, sample_info$sample_key)
)

for (i in seq_len(nrow(sample_info))) {
  sample_key <- sample_info$sample_key[[i]]
  path <- file.path(count_dir, paste0(sample_key, ".counts.tsv"))
  if (!file.exists(path)) stop("Missing count file: ", path)

  x <- read.delim(
    path,
    header = FALSE,
    col.names = c("chromosome", "start_0based", "end", "count"),
    colClasses = c("character", "integer", "integer", "integer")
  )
  if (nrow(x) != nrow(provenance)) {
    stop(sample_key, " has ", nrow(x), " rows; expected ", nrow(provenance))
  }
  if (!all(x$chromosome == provenance$chromosome) ||
      !all(x$start_0based + 1L == provenance$start_1based) ||
      !all(x$end == provenance$end_1based)) {
    stop(sample_key, " peak coordinates do not match provenance")
  }
  counts[, i] <- x$count
}
storage.mode(counts) <- "integer"

sample_info$consensus_library_size <- as.numeric(colSums(counts))
sample_info$fragments_per_vglut1_cell <- (
  sample_info$consensus_library_size / sample_info$n_vglut1_cells
)
write_tsv(sample_info, file.path(qc_dir, "sample_recount_summary.tsv"))

saveRDS(
  list(counts = counts, sample_metadata = sample_info, provenance = provenance),
  file.path(matrix_dir, "BLA_PC_consensus_pseudobulk_counts.rds")
)
matrix_export <- data.frame(peak_id = rownames(counts), counts, check.names = FALSE)
write_tsv(
  matrix_export,
  gzfile(file.path(matrix_dir, "BLA_PC_consensus_pseudobulk_counts.tsv.gz"))
)
rm(matrix_export)

contrast_specs <- list(
  overall = list(
    type = "region",
    groups = c("P_A", "U_A", "P_R", "U_R"),
    title = "Overall BLA vs PC",
    positive = "Higher in BLA",
    negative = "Higher in PC",
    x_label = "log2 fold change (BLA - PC)"
  ),
  P_A = list(
    type = "region",
    groups = "P_A",
    title = "Acquisition: paired",
    positive = "Higher in BLA",
    negative = "Higher in PC",
    x_label = "log2 fold change (BLA - PC)"
  ),
  U_A = list(
    type = "region",
    groups = "U_A",
    title = "Acquisition: unpaired",
    positive = "Higher in BLA",
    negative = "Higher in PC",
    x_label = "log2 fold change (BLA - PC)"
  ),
  P_R = list(
    type = "region",
    groups = "P_R",
    title = "Retrieval: paired",
    positive = "Higher in BLA",
    negative = "Higher in PC",
    x_label = "log2 fold change (BLA - PC)"
  ),
  U_R = list(
    type = "region",
    groups = "U_R",
    title = "Retrieval: unpaired",
    positive = "Higher in BLA",
    negative = "Higher in PC",
    x_label = "log2 fold change (BLA - PC)"
  ),
  acquisition_interaction = list(
    type = "interaction",
    groups = c("P_A", "U_A"),
    paired_group = "P_A",
    title = "Acquisition region-by-pairing interaction",
    positive = "Larger BLA-PC difference in P_A",
    negative = "Larger BLA-PC difference in U_A",
    x_label = "interaction log2FC: (BLA-PC)P_A - (BLA-PC)U_A"
  ),
  retrieval_interaction = list(
    type = "interaction",
    groups = c("P_R", "U_R"),
    paired_group = "P_R",
    title = "Retrieval region-by-pairing interaction",
    positive = "Larger BLA-PC difference in P_R",
    negative = "Larger BLA-PC difference in U_R",
    x_label = "interaction log2FC: (BLA-PC)P_R - (BLA-PC)U_R"
  )
)

fit_one_contrast <- function(name, spec) {
  keep_samples <- sample_info$behavior_group %in% spec$groups
  info <- sample_info[keep_samples, , drop = FALSE]
  y_counts <- counts[, info$sample_key, drop = FALSE]
  animal <- factor(info$animal_id)
  region_bla <- as.integer(info$region == "BLA")

  if (spec$type == "region") {
    design <- model.matrix(~ animal + region_bla)
    coefficient <- "region_bla"
  } else {
    paired <- as.integer(info$behavior_group == spec$paired_group)
    region_pairing_interaction <- region_bla * paired
    design <- model.matrix(~ animal + region_bla + region_pairing_interaction)
    coefficient <- "region_pairing_interaction"
  }

  if (qr(design)$rank != ncol(design)) {
    stop(name, " design matrix is not full rank")
  }

  dge <- DGEList(counts = y_counts)
  keep_peaks <- filterByExpr(
    dge,
    design = design,
    min.count = filter_min_count,
    min.total.count = filter_min_total_count
  )
  dge <- dge[keep_peaks, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  dge <- estimateDisp(dge, design, robust = TRUE)
  fit <- glmQLFit(dge, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = coefficient)

  tab <- topTags(test, n = Inf, sort.by = "none")$table
  tab$peak_id <- rownames(tab)
  tab <- merge(
    tab,
    provenance,
    by = "peak_id",
    all.x = TRUE,
    sort = FALSE
  )
  tab <- tab[match(rownames(test$table), tab$peak_id), , drop = FALSE]
  tab$contrast <- name
  tab$nearest_gene <- NA_character_
  tab$distance_to_gene <- NA_real_
  tab <- tab[, c(
    "contrast", "peak_id", "chromosome", "start_1based", "end_1based",
    "width", "source", "detected_in_BLA", "detected_in_PC",
    "nearest_gene", "distance_to_gene",
    "logFC", "logCPM", "F", "PValue", "FDR"
  )]

  list(
    table = tab,
    dge = dge,
    design = design,
    n_samples = nrow(info),
    residual_df = nrow(design) - ncol(design)
  )
}

message("Fitting paired edgeR models")
results <- lapply(names(contrast_specs), function(name) {
  fit_one_contrast(name, contrast_specs[[name]])
})
names(results) <- names(contrast_specs)

message("Annotating leading peaks")
annotation_candidates <- unique(unlist(lapply(results, function(x) {
  tab <- x$table
  sig <- tab$peak_id[tab$FDR < fdr_cutoff & abs(tab$logFC) >= lfc_cutoff]
  leading <- head(tab$peak_id[order(tab$FDR, tab$PValue, -abs(tab$logFC))], 1000L)
  c(sig, leading)
})))
annotation_candidates <- head(annotation_candidates, 10000L)

bla_obj <- readRDS(bla_rds_path)
closest <- tryCatch(
  suppressWarnings(ClosestFeature(bla_obj, regions = annotation_candidates)),
  error = function(e) {
    warning("ClosestFeature failed: ", conditionMessage(e))
    NULL
  }
)
rm(bla_obj)
gc()

annotation <- data.frame(
  peak_id = annotation_candidates,
  nearest_gene = NA_character_,
  distance_to_gene = NA_real_,
  stringsAsFactors = FALSE
)
if (!is.null(closest) && nrow(closest)) {
  query_col <- intersect(c("query_region", "region", "peak"), colnames(closest))[1]
  gene_col <- intersect(c("gene_name", "gene", "symbol"), colnames(closest))[1]
  dist_col <- intersect(c("distance", "distance_to_tss"), colnames(closest))[1]
  if (is.na(query_col)) query_col <- colnames(closest)[1]
  m <- match(annotation$peak_id, closest[[query_col]])
  if (!is.na(gene_col)) annotation$nearest_gene <- closest[[gene_col]][m]
  if (!is.na(dist_col)) {
    annotation$distance_to_gene <- as.numeric(closest[[dist_col]][m])
  }
}

for (name in names(results)) {
  tab <- results[[name]]$table
  m <- match(tab$peak_id, annotation$peak_id)
  tab$nearest_gene <- annotation$nearest_gene[m]
  tab$distance_to_gene <- annotation$distance_to_gene[m]
  results[[name]]$table <- tab
  write_tsv(tab, file.path(table_dir, paste0(name, "_DAR.tsv.gz")))
}

make_volcano <- function(name, tab, spec, limits = NULL) {
  make_vglut1_volcano(
    tab = tab,
    positive_label = spec$positive,
    negative_label = spec$negative,
    id_column = "peak_id",
    title = spec$title,
    subtitle = paste0(
      "Paired by animal; ", results[[name]]$n_samples,
      " libraries; edgeR QL"
    ),
    x_label = spec$x_label,
    fdr_cutoff = fdr_cutoff,
    lfc_cutoff = lfc_cutoff,
    limits = limits
  )
}

behavior_limits <- volcano_limits(lapply(results[c("P_A", "U_A", "P_R", "U_R")], `[[`, "table"))
interaction_limits <- volcano_limits(lapply(results[c("acquisition_interaction", "retrieval_interaction")], `[[`, "table"))
overall_limits <- volcano_limits(list(results$overall$table))

plots <- list()
for (name in names(results)) {
  plot_limits <- if (name == "overall") {
    overall_limits
  } else if (grepl("interaction$", name)) {
    interaction_limits
  } else {
    behavior_limits
  }
  plots[[name]] <- make_volcano(
    name, results[[name]]$table, contrast_specs[[name]], plot_limits
  )
  ggsave(
    file.path(plot_dir, paste0(name, "_volcano.png")),
    plots[[name]], width = 7.5, height = 6, dpi = 300, bg = "white"
  )
  ggsave(
    file.path(plot_dir, paste0(name, "_volcano.pdf")),
    plots[[name]], width = 7.5, height = 6, device = grDevices::pdf
  )
}

group_grid <- (
  plots$P_A + plots$U_A
) / (
  plots$P_R + plots$U_R
) +
  plot_annotation(
    title = "BLA versus PC differential accessibility in VGLUT1 neurons",
    subtitle = "Behavior-specific paired comparisons",
    theme = vglut1_annotation_theme
  )
ggsave(
  file.path(plot_dir, "behavior_specific_region_volcano_grid.png"),
  group_grid, width = 15, height = 12, dpi = 300, bg = "white"
)
ggsave(
  file.path(plot_dir, "behavior_specific_region_volcano_grid.pdf"),
  group_grid, width = 15, height = 12, device = grDevices::pdf
)

interaction_grid <- plots$acquisition_interaction + plots$retrieval_interaction +
  plot_annotation(
    title = "Region-by-pairing accessibility interactions",
    subtitle = "Difference in paired-versus-unpaired BLA-PC effects",
    theme = vglut1_annotation_theme
  )
ggsave(
  file.path(plot_dir, "region_by_pairing_interaction_volcano_grid.png"),
  interaction_grid, width = 15, height = 6, dpi = 300, bg = "white"
)
ggsave(
  file.path(plot_dir, "region_by_pairing_interaction_volcano_grid.pdf"),
  interaction_grid, width = 15, height = 6, device = grDevices::pdf
)

overall_dge <- results$overall$dge
mds <- plotMDS(overall_dge, plot = FALSE)
mds_df <- data.frame(
  sample_key = colnames(overall_dge),
  MDS1 = mds$x,
  MDS2 = mds$y,
  stringsAsFactors = FALSE
)
mds_df <- merge(mds_df, sample_info, by = "sample_key", sort = FALSE)
write_tsv(mds_df, file.path(qc_dir, "sample_MDS_coordinates.tsv"))
mds_plot <- ggplot(
  mds_df,
  aes(MDS1, MDS2, colour = region, shape = behavior_group, label = animal_id)
) +
  geom_point(size = 3) +
  geom_text_repel(size = 2.7, show.legend = FALSE, seed = 20260724) +
  scale_colour_manual(values = c(BLA = "#D7191C", PC = "#2C7BB6")) +
  labs(
    title = "Consensus-peak pseudobulk MDS",
    subtitle = "Labels are matched animal IDs",
    colour = "Region",
    shape = "Behavior group"
  ) +
  theme_classic(base_size = 11)
ggsave(
  file.path(plot_dir, "sample_MDS.png"),
  mds_plot, width = 8, height = 6, dpi = 300, bg = "white"
)
ggsave(
  file.path(plot_dir, "sample_MDS.pdf"),
  mds_plot, width = 8, height = 6, device = grDevices::pdf
)

summary_rows <- lapply(names(results), function(name) {
  tab <- results[[name]]$table
  spec <- contrast_specs[[name]]
  data.frame(
    contrast = name,
    description = spec$title,
    n_samples = results[[name]]$n_samples,
    residual_df = results[[name]]$residual_df,
    n_peaks_total = nrow(counts),
    n_peaks_tested = nrow(tab),
    n_positive = sum(tab$FDR < fdr_cutoff & tab$logFC >= lfc_cutoff),
    n_negative = sum(tab$FDR < fdr_cutoff & tab$logFC <= -lfc_cutoff),
    n_fdr_significant = sum(tab$FDR < fdr_cutoff),
    positive_direction = spec$positive,
    negative_direction = spec$negative,
    stringsAsFactors = FALSE
  )
})
summary_table <- do.call(rbind, summary_rows)
write_tsv(summary_table, file.path(out_dir, "DAR_summary.tsv"))

top_for_report <- function(name, n = 5L) {
  tab <- results[[name]]$table
  tab <- tab[order(tab$FDR, tab$PValue, -abs(tab$logFC)), ]
  head(tab[, c(
    "peak_id", "nearest_gene", "source", "logFC", "PValue", "FDR"
  )], n)
}

format_markdown_table <- function(df) {
  df$logFC <- sprintf("%.3f", df$logFC)
  df$PValue <- format(df$PValue, scientific = TRUE, digits = 3)
  df$FDR <- format(df$FDR, scientific = TRUE, digits = 3)
  df[is.na(df)] <- ""
  header <- paste0("| ", paste(colnames(df), collapse = " | "), " |")
  divider <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  rows <- apply(df, 1, function(x) paste0("| ", paste(x, collapse = " | "), " |"))
  paste(c(header, divider, rows), collapse = "\n")
}

summary_md <- summary_table[, c(
  "contrast", "n_samples", "residual_df", "n_peaks_tested",
  "n_positive", "n_negative", "n_fdr_significant"
)]
summary_header <- paste0("| ", paste(colnames(summary_md), collapse = " | "), " |")
summary_divider <- paste0("|", paste(rep("---", ncol(summary_md)), collapse = "|"), "|")
summary_body <- apply(
  summary_md, 1,
  function(x) paste0("| ", paste(x, collapse = " | "), " |")
)

report_lines <- c(
  "# BLA–PC consensus-peak differential accessibility report",
  "",
  "## Analysis design",
  "",
  paste0(
    "- ", nrow(provenance),
    " non-overlapping consensus peaks constructed from the BLA and PC RDS assays."
  ),
  paste0(
    "- ", sum(provenance$source == "BLA_and_PC"),
    " peaks supported by both input assays; ",
    sum(provenance$source == "BLA_only"), " BLA-only and ",
    sum(provenance$source == "PC_only"), " PC-only candidates."
  ),
  paste0(
    "- ", sum(sample_info$n_vglut1_cells),
    " VGLUT1 neurons across 24 libraries from 12 matched animals."
  ),
  "- Fragments were recounted against identical genomic intervals before testing.",
  "- Peak counts were aggregated by biological-replicate library.",
  "- Models used animal as a blocking factor, preserving the paired BLA–PC design.",
  paste0(
    "- Significant DAR: FDR < ", fdr_cutoff,
    " and absolute log2FC >= ", lfc_cutoff, "."
  ),
  "",
  "## Contrast summary",
  "",
  summary_header,
  summary_divider,
  summary_body,
  "",
  "For region contrasts, positive log2FC means greater accessibility in BLA and",
  "negative log2FC means greater accessibility in PC. Interaction log2FC measures",
  "whether the paired-versus-unpaired BLA–PC difference changes between conditions.",
  "",
  "## Overall BLA–PC leading peaks",
  "",
  format_markdown_table(top_for_report("overall")),
  "",
  "## Acquisition interaction leading peaks",
  "",
  format_markdown_table(top_for_report("acquisition_interaction")),
  "",
  "## Retrieval interaction leading peaks",
  "",
  format_markdown_table(top_for_report("retrieval_interaction")),
  "",
  "## Figures",
  "",
  "![Pseudobulk MDS](plots/sample_MDS.png)",
  "",
  "![Behavior-specific region contrasts](plots/behavior_specific_region_volcano_grid.png)",
  "",
  "![Region-by-pairing interactions](plots/region_by_pairing_interaction_volcano_grid.png)",
  "",
  "## Interpretation boundary",
  "",
  "The overall region contrast measures a large anatomical difference and may also",
  "reflect differences in the composition of VGLUT1 neuronal subtypes. BLA and PC were",
  "produced by separate Cell Ranger ARC aggregations, so a region-wide technical effect",
  "cannot be distinguished from anatomy in the overall contrast. The interaction",
  "contrasts are more directly relevant to region-specific conditioning responses and",
  "are less sensitive to a constant region-wide batch effect. Peak-to-gene annotation",
  "is proximity-based and does not prove regulation.",
  "",
  "## Reproducibility",
  "",
  "- Full peak-level results are in `tables/`.",
  "- The common pseudobulk count matrix is in `matrix/`.",
  "- Per-sample recount and MDS QC are in `qc/`.",
  "- Model and package details are recorded in `analysis_manifest.rds` and",
  "  `sessionInfo.txt`."
)
writeLines(report_lines, file.path(out_dir, "REPORT.md"))

saveRDS(
  list(
    inputs = list(
      count_dir = count_dir,
      provenance = provenance_path,
      sample_metadata = sample_metadata_path,
      BLA_RDS = bla_rds_path
    ),
    thresholds = list(
      FDR = fdr_cutoff,
      absolute_log2FC = lfc_cutoff,
      filter_min_count = filter_min_count,
      filter_min_total_count = filter_min_total_count
    ),
    paired_by = "animal_id",
    summary = summary_table,
    contrast_specs = contrast_specs
  ),
  file.path(out_dir, "analysis_manifest.rds")
)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("BLA-PC consensus DAR analysis complete: ", normalizePath(out_dir))
