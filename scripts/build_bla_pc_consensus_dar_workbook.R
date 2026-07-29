#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(openxlsx))

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[[1]] else "results/BLA_PC_consensus_DAR"
out_file <- if (length(args) >= 2) args[[2]] else
  file.path(base_dir, "BLA_PC_consensus_DAR_report.xlsx")

navy <- "#17365D"
blue <- "#D9EAF7"
light_blue <- "#EAF3F8"
orange <- "#FCE4D6"
green <- "#E2F0D9"
grey <- "#E7E6E6"
white <- "#FFFFFF"

title_style <- createStyle(
  fontSize = 18, fontColour = white, textDecoration = "bold",
  fgFill = navy, halign = "left", valign = "center"
)
section_style <- createStyle(
  fontSize = 12, fontColour = navy, textDecoration = "bold",
  fgFill = blue, border = "Bottom", borderColour = navy
)
header_style <- createStyle(
  fontColour = white, textDecoration = "bold", fgFill = navy,
  border = "Bottom", borderColour = white, halign = "center"
)
note_style <- createStyle(wrapText = TRUE, valign = "top", fontColour = "#404040")
int_style <- createStyle(numFmt = "#,##0")
fc_style <- createStyle(numFmt = "0.000")
sci_style <- createStyle(numFmt = "0.00E+00")

wb <- createWorkbook(creator = "SOC epigenetics DAR workflow")
addWorksheet(wb, "README", gridLines = FALSE, tabColour = navy)

writeData(wb, "README", "BLA-PC consensus-peak DAR report", startRow = 1, startCol = 1)
mergeCells(wb, "README", cols = 1:8, rows = 1)
addStyle(wb, "README", title_style, rows = 1, cols = 1:8)
setRowHeights(wb, "README", 1, 30)

writeData(wb, "README", "Key findings", startRow = 3, startCol = 1)
mergeCells(wb, "README", cols = 1:8, rows = 3)
addStyle(wb, "README", section_style, rows = 3, cols = 1:8)

findings <- data.frame(
  Item = c(
    "Consensus recount",
    "Overall BLA vs PC",
    "Acquisition interaction",
    "Retrieval interaction",
    "Interpretation boundary"
  ),
  Result = c(
    "132,475 common peaks; 24 libraries; 12 matched animals; 13,552 VGLUT1 neurons.",
    "48,713 peaks at FDR < 0.05; 42,413 also met |log2FC| >= 0.5.",
    "Two peaks met FDR < 0.05 and |log2FC| >= 0.5. Negative effects indicate a larger BLA-PC difference in unpaired acquisition.",
    "No peak met FDR < 0.05.",
    "BLA and PC came from separate Cell Ranger ARC aggregations. Overall region effects can include anatomy, subtype composition, and a constant region-level processing effect; interaction results are the primary behavior-specific readout."
  ),
  stringsAsFactors = FALSE
)
writeData(wb, "README", findings, startRow = 5, headerStyle = header_style)
addStyle(wb, "README", note_style, rows = 6:(5 + nrow(findings)), cols = 1:2, gridExpand = TRUE)
setColWidths(wb, "README", cols = 1, widths = 25)
setColWidths(wb, "README", cols = 2, widths = 105)
setRowHeights(wb, "README", rows = 6:(5 + nrow(findings)), heights = 36)

writeData(wb, "README", "Workbook guide", startRow = 12, startCol = 1)
mergeCells(wb, "README", cols = 1:8, rows = 12)
addStyle(wb, "README", section_style, rows = 12, cols = 1:8)
guide <- data.frame(
  Sheet = c(
    "Summary", "Sample_QC", "Acq_interaction_hits",
    "Overall_DAR", "P_A_DAR", "U_A_DAR", "P_R_DAR", "U_R_DAR",
    "Acq_interaction", "Ret_interaction"
  ),
  Contents = c(
    "Contrast-level counts and model degrees of freedom.",
    "Per-library VGLUT1 cell counts and consensus-fragment totals.",
    "Animal-level normalized accessibility values for the two significant acquisition interaction peaks.",
    "All tested peaks: overall paired BLA-PC contrast.",
    "All tested peaks: paired-acquisition region contrast.",
    "All tested peaks: unpaired-acquisition region contrast.",
    "All tested peaks: paired-retrieval region contrast.",
    "All tested peaks: unpaired-retrieval region contrast.",
    "All tested peaks: acquisition region-by-pairing interaction.",
    "All tested peaks: retrieval region-by-pairing interaction."
  ),
  stringsAsFactors = FALSE
)
writeData(wb, "README", guide, startRow = 14, headerStyle = header_style)
addStyle(wb, "README", note_style, rows = 15:(14 + nrow(guide)), cols = 1:2, gridExpand = TRUE)
freezePane(wb, "README", firstActiveRow = 5)

write_table_sheet <- function(sheet, dat, tab_colour = blue) {
  addWorksheet(wb, sheet, gridLines = FALSE, tabColour = tab_colour)
  writeData(wb, sheet, dat, startRow = 1, startCol = 1, headerStyle = header_style,
            withFilter = TRUE)
  freezePane(wb, sheet, firstActiveRow = 2, firstActiveCol = 3)
  setColWidths(wb, sheet, cols = seq_along(dat), widths = 13)
  text_cols <- which(names(dat) %in% c(
    "contrast", "peak_id", "source", "nearest_gene", "region", "library_id",
    "animal_id", "behavior_group", "sample_key"
  ))
  if (length(text_cols)) setColWidths(wb, sheet, cols = text_cols, widths = 20)
  peak_col <- match("peak_id", names(dat))
  if (!is.na(peak_col)) setColWidths(wb, sheet, cols = peak_col, widths = 25)
  num_rows <- nrow(dat) + 1L
  int_cols <- which(names(dat) %in% c(
    "start_1based", "end_1based", "width", "distance_to_gene",
    "n_samples", "residual_df", "n_peaks_tested", "n_positive", "n_negative",
    "n_fdr_significant", "n_vglut1_cells", "consensus_library_size"
  ))
  if (length(int_cols) && num_rows > 1L)
    addStyle(wb, sheet, int_style, rows = 2:num_rows, cols = int_cols, gridExpand = TRUE)
  fc_cols <- which(names(dat) %in% c(
    "logFC", "logCPM", "F", "fragments_per_vglut1_cell",
    "logCPM.BLA", "logCPM.PC", "delta_BLA_minus_PC"
  ))
  if (length(fc_cols) && num_rows > 1L)
    addStyle(wb, sheet, fc_style, rows = 2:num_rows, cols = fc_cols, gridExpand = TRUE)
  sci_cols <- which(names(dat) %in% c("PValue", "FDR"))
  if (length(sci_cols) && num_rows > 1L)
    addStyle(wb, sheet, sci_style, rows = 2:num_rows, cols = sci_cols, gridExpand = TRUE)
  fdr_col <- match("FDR", names(dat))
  if (!is.na(fdr_col) && num_rows > 1L) {
    conditionalFormatting(
      wb, sheet, cols = fdr_col, rows = 2:num_rows,
      rule = "<0.05", style = createStyle(bgFill = green)
    )
  }
  logfc_col <- match("logFC", names(dat))
  if (!is.na(logfc_col) && num_rows > 1L) {
    conditionalFormatting(
      wb, sheet, cols = logfc_col, rows = 2:num_rows,
      rule = ">0.5", style = createStyle(fontColour = "#C00000")
    )
    conditionalFormatting(
      wb, sheet, cols = logfc_col, rows = 2:num_rows,
      rule = "<-0.5", style = createStyle(fontColour = "#0070C0")
    )
  }
}

summary_dat <- read.delim(file.path(base_dir, "DAR_summary.tsv"), check.names = FALSE)
sample_qc <- read.delim(file.path(base_dir, "qc", "sample_recount_summary.tsv"),
                       check.names = FALSE)
interaction_hits <- read.delim(
  file.path(base_dir, "qc", "acquisition_interaction_peak_logCPM.tsv"),
  check.names = FALSE
)
write_table_sheet("Summary", summary_dat, navy)
write_table_sheet("Sample_QC", sample_qc, grey)
write_table_sheet("Acq_interaction_hits", interaction_hits, orange)

table_map <- c(
  Overall_DAR = "overall_DAR.tsv.gz",
  P_A_DAR = "P_A_DAR.tsv.gz",
  U_A_DAR = "U_A_DAR.tsv.gz",
  P_R_DAR = "P_R_DAR.tsv.gz",
  U_R_DAR = "U_R_DAR.tsv.gz",
  Acq_interaction = "acquisition_interaction_DAR.tsv.gz",
  Ret_interaction = "retrieval_interaction_DAR.tsv.gz"
)
for (sheet in names(table_map)) {
  message("Adding ", sheet)
  dat <- read.delim(file.path(base_dir, "tables", table_map[[sheet]]),
                    check.names = FALSE)
  write_table_sheet(
    sheet, dat,
    if (grepl("interaction", sheet, ignore.case = TRUE)) orange else light_blue
  )
}

activeSheet(wb) <- "README"
saveWorkbook(wb, out_file, overwrite = TRUE)
message("Wrote ", normalizePath(out_file))
