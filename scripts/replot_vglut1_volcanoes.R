#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(readr)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file))
source(file.path(script_dir, "vglut1_volcano_style.R"))

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else {
  normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
}

fdr_cutoff <- 0.05
lfc_cutoff <- 0.5

save_pair <- function(plot, stem, width, height) {
  ggsave(
    paste0(stem, ".png"), plot,
    width = width, height = height, dpi = 300, bg = "white"
  )
  ggsave(
    paste0(stem, ".pdf"), plot,
    width = width, height = height, device = grDevices::pdf
  )
}

replot_regional <- function(result_name, cell_label) {
  result_dir <- file.path(project_dir, "results", result_name)
  plot_dir <- file.path(result_dir, "plots")
  summary <- read_tsv(
    file.path(result_dir, "DAR_summary.tsv"), show_col_types = FALSE
  )
  keys <- c(
    "BLA_acquisition", "BLA_retrieval",
    "PC_acquisition", "PC_retrieval"
  )
  tables <- setNames(lapply(keys, function(key) {
    read_tsv(
      file.path(result_dir, "tables", paste0(key, "_DAR.tsv")),
      col_types = cols(
        peak = col_character(),
        nearest_gene = col_character(),
        distance_to_gene = col_double(),
        .default = col_guess()
      ),
      show_col_types = FALSE
    )
  }), keys)
  shared_limits <- volcano_limits(tables)

  plots <- setNames(lapply(keys, function(key) {
    parts <- strsplit(key, "_", fixed = TRUE)[[1]]
    region <- parts[[1]]
    contrast <- parts[[2]]
    row <- summary[
      summary$region == region & summary$contrast == contrast,
      , drop = FALSE
    ]
    numerator <- row$numerator[[1]]
    denominator <- row$denominator[[1]]
    region_label <- if (region == "PC") "Piriform cortex" else "BLA"

    make_vglut1_volcano(
      tab = tables[[key]],
      positive_label = paste0("Higher in ", numerator),
      negative_label = paste0("Higher in ", denominator),
      id_column = "peak",
      title = paste(region_label, contrast),
      subtitle = paste0(
        numerator, " vs ", denominator, " (",
        row$n_libraries_numerator[[1]], " vs ",
        row$n_libraries_denominator[[1]],
        " libraries; pseudobulk edgeR QL)"
      ),
      x_label = paste0(
        "log2 fold change (", numerator, " - ", denominator, ")"
      ),
      fdr_cutoff = fdr_cutoff,
      lfc_cutoff = lfc_cutoff,
      limits = shared_limits
    )
  }), keys)

  for (key in keys) {
    save_pair(
      plots[[key]], file.path(plot_dir, paste0(key, "_volcano")), 7.5, 6
    )
  }

  grid <- (
    plots$BLA_acquisition + plots$BLA_retrieval
  ) / (
    plots$PC_acquisition + plots$PC_retrieval
  ) + plot_annotation(
    title = paste0("Differential chromatin accessibility in ", cell_label, " neurons"),
    subtitle = paste0(
      "Significant: FDR < ", fdr_cutoff,
      " and |log2FC| >= ", lfc_cutoff
    ),
    theme = vglut1_annotation_theme
  )
  save_pair(
    grid, file.path(plot_dir, "VGLUT1_DAR_volcano_grid"), 15, 12
  )
}

replot_consensus <- function() {
  result_dir <- file.path(project_dir, "results", "BLA_PC_consensus_DAR")
  plot_dir <- file.path(result_dir, "plots")
  summary <- read_tsv(
    file.path(result_dir, "DAR_summary.tsv"), show_col_types = FALSE
  )
  specs <- list(
    overall = list(
      title = "Overall BLA versus PC",
      positive = "Higher in BLA", negative = "Higher in PC",
      x = "log2 fold change (BLA - PC)"
    ),
    P_A = list(
      title = "Acquisition: paired",
      positive = "Higher in BLA", negative = "Higher in PC",
      x = "log2 fold change (BLA - PC)"
    ),
    U_A = list(
      title = "Acquisition: unpaired",
      positive = "Higher in BLA", negative = "Higher in PC",
      x = "log2 fold change (BLA - PC)"
    ),
    P_R = list(
      title = "Retrieval: paired",
      positive = "Higher in BLA", negative = "Higher in PC",
      x = "log2 fold change (BLA - PC)"
    ),
    U_R = list(
      title = "Retrieval: unpaired",
      positive = "Higher in BLA", negative = "Higher in PC",
      x = "log2 fold change (BLA - PC)"
    ),
    acquisition_interaction = list(
      title = "Acquisition region-by-pairing interaction",
      positive = "Larger BLA-PC difference in P_A",
      negative = "Larger BLA-PC difference in U_A",
      x = "interaction log2FC: (BLA-PC)P_A - (BLA-PC)U_A"
    ),
    retrieval_interaction = list(
      title = "Retrieval region-by-pairing interaction",
      positive = "Larger BLA-PC difference in P_R",
      negative = "Larger BLA-PC difference in U_R",
      x = "interaction log2FC: (BLA-PC)P_R - (BLA-PC)U_R"
    )
  )
  tables <- lapply(names(specs), function(name) {
    read_tsv(
      file.path(result_dir, "tables", paste0(name, "_DAR.tsv.gz")),
      col_types = cols(
        peak_id = col_character(),
        nearest_gene = col_character(),
        distance_to_gene = col_double(),
        .default = col_guess()
      ),
      show_col_types = FALSE
    )
  })
  names(tables) <- names(specs)

  limits <- list(
    overall = volcano_limits(tables["overall"]),
    behavior = volcano_limits(tables[c("P_A", "U_A", "P_R", "U_R")]),
    interaction = volcano_limits(tables[c(
      "acquisition_interaction", "retrieval_interaction"
    )])
  )
  plots <- lapply(names(specs), function(name) {
    spec <- specs[[name]]
    row <- summary[summary$contrast == name, , drop = FALSE]
    family <- if (name == "overall") "overall" else if (
      grepl("interaction$", name)
    ) "interaction" else "behavior"
    make_vglut1_volcano(
      tab = tables[[name]],
      positive_label = spec$positive,
      negative_label = spec$negative,
      id_column = "peak_id",
      title = spec$title,
      subtitle = paste0(
        "Paired by animal; ", row$n_samples[[1]], " libraries; edgeR QL"
      ),
      x_label = spec$x,
      fdr_cutoff = fdr_cutoff,
      lfc_cutoff = lfc_cutoff,
      limits = limits[[family]]
    )
  })
  names(plots) <- names(specs)

  for (name in names(plots)) {
    save_pair(
      plots[[name]], file.path(plot_dir, paste0(name, "_volcano")), 7.5, 6
    )
  }
  behavior_grid <- (plots$P_A + plots$U_A) / (plots$P_R + plots$U_R) +
    plot_annotation(
      title = "BLA versus PC differential accessibility in VGLUT1 neurons",
      subtitle = "Behavior-specific paired comparisons",
      theme = vglut1_annotation_theme
    )
  interaction_grid <- plots$acquisition_interaction + plots$retrieval_interaction +
    plot_annotation(
      title = "Region-by-pairing accessibility interactions",
      subtitle = "Difference in paired-versus-unpaired BLA-PC effects",
      theme = vglut1_annotation_theme
    )
  save_pair(
    behavior_grid,
    file.path(plot_dir, "behavior_specific_region_volcano_grid"),
    15, 12
  )
  save_pair(
    interaction_grid,
    file.path(plot_dir, "region_by_pairing_interaction_volcano_grid"),
    15, 6
  )
}

replot_regional("VGLUT1_DAR", "VGLUT1")
replot_regional("VGLUT1_Fos_positive_DAR", "Fos+ VGLUT1")
replot_consensus()
message("Volcano plots regenerated with shared formatting and panel-family axes")
