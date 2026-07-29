#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(openxlsx))

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[[1]] else "results/VGLUT1_DAR"
output_file <- if (length(args) >= 2L) args[[2]] else
  "outputs/vglut1_dar_excel/VGLUT1_significant_DARs_BLA_PC.xlsx"
interaction_dir <- if (length(args) >= 3L) args[[3]] else
  "results/BLA_PC_consensus_DAR"

fdr_cutoff <- 0.05
lfc_cutoff <- 0.5
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

files <- c(
  BLA_acquisition = "BLA_acquisition_DAR.tsv",
  BLA_retrieval = "BLA_retrieval_DAR.tsv",
  PC_acquisition = "PC_acquisition_DAR.tsv",
  PC_retrieval = "PC_retrieval_DAR.tsv"
)

tables <- lapply(files, function(filename) {
  read.delim(file.path(input_dir, "tables", filename), check.names = FALSE)
})

significant <- lapply(tables, function(x) {
  x[x$FDR < fdr_cutoff & abs(x$logFC) >= lfc_cutoff, , drop = FALSE]
})

combined <- do.call(rbind, significant)
rownames(combined) <- NULL

parse_peak <- function(peaks) {
  parts <- strsplit(peaks, "-", fixed = TRUE)
  data.frame(
    chromosome = vapply(parts, `[[`, character(1), 1L),
    start_1based = as.numeric(vapply(parts, `[[`, character(1), 2L)),
    end_1based = as.numeric(vapply(parts, `[[`, character(1), 3L)),
    stringsAsFactors = FALSE
  )
}

if (nrow(combined)) {
  coords <- parse_peak(combined$peak)
  combined$direction <- ifelse(
    combined$logFC > 0,
    paste0("Higher in ", combined$numerator),
    paste0("Higher in ", combined$denominator)
  )
  combined <- cbind(
    combined[, c("region", "contrast", "numerator", "denominator"), drop = FALSE],
    coords,
    peak = combined$peak,
    nearest_gene = combined$nearest_gene,
    distance_to_gene = combined$distance_to_gene,
    direction = combined$direction,
    log2FC = combined$logFC,
    logCPM = combined$logCPM,
    F_statistic = combined$F,
    PValue = combined$PValue,
    FDR = combined$FDR
  )
  combined <- combined[order(combined$region, combined$contrast, combined$FDR), ]
}

summary_rows <- do.call(rbind, lapply(names(tables), function(name) {
  x <- tables[[name]]
  sig <- significant[[name]]
  data.frame(
    region = unique(x$region),
    contrast = unique(x$contrast),
    comparison = paste0(unique(x$numerator), " vs ", unique(x$denominator)),
    peaks_tested = nrow(x),
    significant_DARs = nrow(sig),
    higher_in_numerator = sum(sig$logFC >= lfc_cutoff),
    higher_in_denominator = sum(sig$logFC <= -lfc_cutoff),
    stringsAsFactors = FALSE
  )
}))
rownames(summary_rows) <- NULL

bla <- combined[combined$region == "BLA", , drop = FALSE]
pc <- combined[combined$region == "PC", , drop = FALSE]

interaction_files <- c(
  acquisition_interaction = "acquisition_interaction_DAR.tsv.gz",
  retrieval_interaction = "retrieval_interaction_DAR.tsv.gz"
)
interaction_tables <- lapply(interaction_files, function(filename) {
  read.delim(file.path(interaction_dir, "tables", filename), check.names = FALSE)
})
interaction_significant <- lapply(interaction_tables, function(x) {
  x[x$FDR < fdr_cutoff & abs(x$logFC) >= lfc_cutoff, , drop = FALSE]
})
interaction_combined <- do.call(rbind, interaction_significant)
rownames(interaction_combined) <- NULL

if (nrow(interaction_combined)) {
  interaction_combined$effect_definition <- ifelse(
    interaction_combined$contrast == "acquisition_interaction",
    "(BLA-PC in P_A) - (BLA-PC in U_A)",
    "(BLA-PC in P_R) - (BLA-PC in U_R)"
  )
  interaction_combined$direction <- ifelse(
    interaction_combined$contrast == "acquisition_interaction" &
      interaction_combined$logFC > 0,
    "Larger BLA-PC difference in P_A",
    ifelse(
      interaction_combined$contrast == "acquisition_interaction",
      "Larger BLA-PC difference in U_A",
      ifelse(
        interaction_combined$logFC > 0,
        "Larger BLA-PC difference in P_R",
        "Larger BLA-PC difference in U_R"
      )
    )
  )
  interaction_combined <- interaction_combined[, c(
    "contrast", "effect_definition", "chromosome", "start_1based",
    "end_1based", "width", "peak_id", "source", "detected_in_BLA",
    "detected_in_PC", "nearest_gene", "distance_to_gene", "direction",
    "logFC", "logCPM", "F", "PValue", "FDR"
  )]
  names(interaction_combined)[names(interaction_combined) == "logFC"] <- "log2FC"
  names(interaction_combined)[names(interaction_combined) == "F"] <- "F_statistic"
  interaction_combined <- interaction_combined[
    order(interaction_combined$contrast, interaction_combined$FDR), ]
}

interaction_summary_source <- read.delim(
  file.path(interaction_dir, "DAR_summary.tsv"), check.names = FALSE
)
interaction_summary <- interaction_summary_source[
  interaction_summary_source$contrast %in% names(interaction_files),
  c(
    "contrast", "description", "n_samples", "residual_df", "n_peaks_total",
    "n_peaks_tested", "n_positive", "n_negative", "n_fdr_significant",
    "positive_direction", "negative_direction"
  ),
  drop = FALSE
]

within_index <- data.frame(
  analysis_type = "Within-region behavior contrast",
  region = combined$region,
  contrast = combined$contrast,
  peak = combined$peak,
  nearest_gene = combined$nearest_gene,
  direction = combined$direction,
  log2FC = combined$log2FC,
  FDR = combined$FDR,
  stringsAsFactors = FALSE
)
interaction_index <- data.frame(
  analysis_type = "Region x behavior interaction",
  region = "BLA vs PC",
  contrast = interaction_combined$contrast,
  peak = interaction_combined$peak_id,
  nearest_gene = interaction_combined$nearest_gene,
  direction = interaction_combined$direction,
  log2FC = interaction_combined$log2FC,
  FDR = interaction_combined$FDR,
  stringsAsFactors = FALSE
)
all_significant_index <- rbind(within_index, interaction_index)
all_significant_index <- all_significant_index[
  order(all_significant_index$analysis_type, all_significant_index$FDR), ]

wb <- createWorkbook(creator = "SOC epigenetics DAR workflow")

navy <- "#17365D"
blue <- "#D9EAF7"
light_blue <- "#EAF3F8"
orange <- "#FCE4D6"
green <- "#E2F0D9"
white <- "#FFFFFF"

title_style <- createStyle(
  fontSize = 18, fontColour = white, textDecoration = "bold",
  fgFill = navy, halign = "left", valign = "center"
)
section_style <- createStyle(
  fontSize = 11, fontColour = navy, textDecoration = "bold",
  fgFill = blue, border = "Bottom", borderColour = navy
)
header_style <- createStyle(
  fontColour = white, textDecoration = "bold", fgFill = navy,
  border = "Bottom", borderColour = white, halign = "center"
)
note_style <- createStyle(wrapText = TRUE, valign = "top")
integer_style <- createStyle(numFmt = "#,##0")
effect_style <- createStyle(numFmt = "0.000")
pvalue_style <- createStyle(numFmt = "0.00E+00")

addWorksheet(wb, "README", gridLines = FALSE, tabColour = navy)
writeData(wb, "README", "Significant VGLUT1 DARs: BLA and piriform cortex",
          startRow = 1, startCol = 1)
mergeCells(wb, "README", cols = 1:8, rows = 1)
addStyle(wb, "README", title_style, rows = 1, cols = 1:8)
setRowHeights(wb, "README", 1, 30)

writeData(wb, "README", "Selection criteria", startRow = 3, startCol = 1)
mergeCells(wb, "README", cols = 1:8, rows = 3)
addStyle(wb, "README", section_style, rows = 3, cols = 1:8)

notes <- data.frame(
  Item = c(
    "Cell population",
    "Significance threshold",
    "Acquisition contrast",
    "Retrieval contrast",
    "Direction",
    "Within-region result",
    "Interaction result"
  ),
  Description = c(
    "All VGLUT1 neurons in each regional RDS; this is not the Fos-positive-only analysis.",
    "FDR < 0.05 and absolute log2 fold change >= 0.5.",
    "P_A versus U_A.",
    "P_R versus U_R.",
    "Positive log2FC means higher accessibility in the numerator group.",
    paste0(
      nrow(bla), " significant BLA DARs and ", nrow(pc),
      " significant PC DARs; no retrieval DAR passed the threshold."
    ),
    paste0(
      nrow(interaction_combined),
      " significant region-by-behavior interaction DARs; all were acquisition interactions."
    )
  ),
  stringsAsFactors = FALSE
)
writeData(wb, "README", notes, startRow = 5, headerStyle = header_style)
addStyle(wb, "README", note_style, rows = 6:(5 + nrow(notes)),
         cols = 1:2, gridExpand = TRUE)
setColWidths(wb, "README", 1, 25)
setColWidths(wb, "README", 2, 95)
setRowHeights(wb, "README", 6:(5 + nrow(notes)), 30)

write_sheet <- function(sheet_name, dat, tab_colour) {
  addWorksheet(wb, sheet_name, gridLines = FALSE, tabColour = tab_colour)
  writeData(
    wb, sheet_name, dat, startRow = 1, startCol = 1,
    headerStyle = header_style, withFilter = TRUE
  )
  freezePane(wb, sheet_name, firstActiveRow = 2, firstActiveCol = 2)
  if (!ncol(dat)) return(invisible(NULL))
  setColWidths(wb, sheet_name, cols = seq_len(ncol(dat)), widths = 14)
  text_cols <- which(names(dat) %in% c(
    "region", "contrast", "comparison", "numerator", "denominator",
    "analysis_type", "description", "effect_definition", "peak", "peak_id",
    "source", "nearest_gene", "direction", "positive_direction",
    "negative_direction"
  ))
  if (length(text_cols)) setColWidths(wb, sheet_name, text_cols, 20)
  peak_col <- match("peak", names(dat))
  if (!is.na(peak_col)) setColWidths(wb, sheet_name, peak_col, 25)
  peak_id_col <- match("peak_id", names(dat))
  if (!is.na(peak_id_col)) setColWidths(wb, sheet_name, peak_id_col, 25)
  n <- nrow(dat) + 1L
  if (n <= 1L) return(invisible(NULL))
  integer_cols <- which(names(dat) %in% c(
    "start_1based", "end_1based", "distance_to_gene", "peaks_tested",
    "significant_DARs", "higher_in_numerator", "higher_in_denominator"
    , "n_samples", "residual_df", "n_peaks_total", "n_peaks_tested",
    "n_positive", "n_negative", "n_fdr_significant"
  ))
  if (length(integer_cols))
    addStyle(wb, sheet_name, integer_style, rows = 2:n,
             cols = integer_cols, gridExpand = TRUE)
  effect_cols <- which(names(dat) %in% c("log2FC", "logCPM", "F_statistic"))
  if (length(effect_cols))
    addStyle(wb, sheet_name, effect_style, rows = 2:n,
             cols = effect_cols, gridExpand = TRUE)
  p_cols <- which(names(dat) %in% c("PValue", "FDR"))
  if (length(p_cols))
    addStyle(wb, sheet_name, pvalue_style, rows = 2:n,
             cols = p_cols, gridExpand = TRUE)
  fdr_col <- match("FDR", names(dat))
  if (!is.na(fdr_col)) {
    conditionalFormatting(
      wb, sheet_name, cols = fdr_col, rows = 2:n,
      rule = "<0.05", style = createStyle(bgFill = green)
    )
  }
}

write_sheet("Summary", summary_rows, navy)
write_sheet("Combined_significant", combined, green)
write_sheet("BLA_significant", bla, orange)
write_sheet("PC_significant", pc, light_blue)
write_sheet("Interaction_summary", interaction_summary, navy)
write_sheet("Interaction_significant", interaction_combined, orange)
write_sheet("All_sig_index", all_significant_index, green)

activeSheet(wb) <- "README"
saveWorkbook(wb, output_file, overwrite = TRUE)
message("Wrote ", normalizePath(output_file))
