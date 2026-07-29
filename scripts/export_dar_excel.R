#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(openxlsx)
})

input_dir <- "results/VGLUT1_DAR"
output_dir <- "outputs/vglut1_dar_excel"
output_file <- file.path(output_dir, "VGLUT1_DAR_all_results.xlsx")

table_files <- c(
  BLA_acquisition = file.path(input_dir, "tables", "BLA_acquisition_DAR.tsv"),
  BLA_retrieval = file.path(input_dir, "tables", "BLA_retrieval_DAR.tsv"),
  PC_acquisition = file.path(input_dir, "tables", "PC_acquisition_DAR.tsv"),
  PC_retrieval = file.path(input_dir, "tables", "PC_retrieval_DAR.tsv")
)
summary_file <- file.path(input_dir, "DAR_summary.tsv")

missing_files <- c(table_files, summary_file)[!file.exists(c(table_files, summary_file))]
if (length(missing_files)) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

tables <- lapply(table_files, read.delim, check.names = FALSE)
expected_columns <- names(tables[[1]])
if (!all(vapply(tables, function(x) identical(names(x), expected_columns), logical(1)))) {
  stop("DAR tables do not have identical columns")
}

all_dar <- do.call(rbind, unname(tables))
rownames(all_dar) <- NULL
all_dar$significance <- ifelse(
  all_dar$FDR < 0.05 & all_dar$logFC >= 0.5,
  paste0("Higher in ", all_dar$numerator),
  ifelse(
    all_dar$FDR < 0.05 & all_dar$logFC <= -0.5,
    paste0("Higher in ", all_dar$denominator),
    "Not significant"
  )
)

summary_df <- read.delim(summary_file, check.names = FALSE)

wb <- createWorkbook(creator = "Codex")
addWorksheet(wb, "Summary", gridLines = FALSE)
addWorksheet(wb, "All_DAR", gridLines = FALSE)

navy <- "#17365D"
blue <- "#D9EAF7"
light_blue <- "#EAF2F8"
light_green <- "#E2F0D9"
light_red <- "#FCE4D6"
light_grey <- "#F2F2F2"
white <- "#FFFFFF"
dark_text <- "#1F1F1F"

title_style <- createStyle(
  fontName = "Aptos Display", fontSize = 16, fontColour = white,
  textDecoration = "bold", fgFill = navy, halign = "left",
  valign = "center"
)
subtitle_style <- createStyle(
  fontName = "Aptos", fontSize = 10, fontColour = dark_text,
  fgFill = light_blue, wrapText = TRUE, valign = "center"
)
header_style <- createStyle(
  fontName = "Aptos", fontSize = 10, fontColour = white,
  textDecoration = "bold", fgFill = navy, halign = "center",
  valign = "center", border = "Bottom", borderColour = "#A6A6A6"
)
integer_style <- createStyle(numFmt = "#,##0", halign = "right")
decimal_style <- createStyle(numFmt = "0.000", halign = "right")
scientific_style <- createStyle(numFmt = "0.00E+00", halign = "right")
fdr_sig_style <- createStyle(fgFill = light_green, fontColour = "#375623")
up_style <- createStyle(fgFill = light_red, fontColour = "#9C0006")
down_style <- createStyle(fgFill = blue, fontColour = "#1F4E78")

mergeCells(wb, "Summary", cols = 1:11, rows = 1)
writeData(wb, "Summary", "VGLUT1 Differential Accessibility Results", startCol = 1, startRow = 1)
addStyle(wb, "Summary", title_style, rows = 1, cols = 1, gridExpand = TRUE)
setRowHeights(wb, "Summary", rows = 1, heights = 28)

mergeCells(wb, "Summary", cols = 1:11, rows = 2)
writeData(
  wb, "Summary",
  paste(
    "Pseudobulk edgeR quasi-likelihood analysis; three biological replicates per group.",
    "Positive log2FC indicates greater accessibility in the paired group.",
    "Significant: FDR < 0.05 and |log2FC| >= 0.5."
  ),
  startCol = 1, startRow = 2
)
addStyle(wb, "Summary", subtitle_style, rows = 2, cols = 1, gridExpand = TRUE)
setRowHeights(wb, "Summary", rows = 2, heights = 38)

writeDataTable(
  wb, "Summary", summary_df, startRow = 4, startCol = 1,
  tableName = "DARSummary", tableStyle = "TableStyleMedium2",
  withFilter = TRUE
)
addStyle(wb, "Summary", header_style, rows = 4, cols = seq_len(ncol(summary_df)), gridExpand = TRUE)
addStyle(
  wb, "Summary", integer_style,
  rows = 5:(nrow(summary_df) + 4), cols = 5:ncol(summary_df), gridExpand = TRUE
)
freezePane(wb, "Summary", firstActiveRow = 5)
setColWidths(
  wb, "Summary", cols = seq_len(ncol(summary_df)),
  widths = c(12, 15, 12, 13, 20, 22, 15, 15, 20, 22, 18)
)

mergeCells(wb, "All_DAR", cols = 1:ncol(all_dar), rows = 1)
writeData(wb, "All_DAR", "Combined DAR peak-level results", startCol = 1, startRow = 1)
addStyle(wb, "All_DAR", title_style, rows = 1, cols = 1, gridExpand = TRUE)
setRowHeights(wb, "All_DAR", rows = 1, heights = 26)

writeDataTable(
  wb, "All_DAR", all_dar, startRow = 3, startCol = 1,
  tableName = "AllDARResults", tableStyle = "TableStyleMedium2",
  withFilter = TRUE
)
addStyle(wb, "All_DAR", header_style, rows = 3, cols = seq_len(ncol(all_dar)), gridExpand = TRUE)
col_index <- setNames(seq_along(names(all_dar)), names(all_dar))
numeric_rows <- 4:(nrow(all_dar) + 3)
addStyle(wb, "All_DAR", integer_style, rows = numeric_rows, cols = col_index["distance_to_gene"], gridExpand = TRUE, stack = TRUE)
addStyle(wb, "All_DAR", decimal_style, rows = numeric_rows, cols = col_index[c("logFC", "logCPM", "F")], gridExpand = TRUE, stack = TRUE)
addStyle(wb, "All_DAR", scientific_style, rows = numeric_rows, cols = col_index[c("PValue", "FDR")], gridExpand = TRUE, stack = TRUE)

conditionalFormatting(
  wb, "All_DAR",
  cols = col_index["FDR"], rows = numeric_rows,
  rule = "<0.05", style = fdr_sig_style, type = "expression"
)
conditionalFormatting(
  wb, "All_DAR",
  cols = col_index["significance"], rows = numeric_rows,
  rule = 'SEARCH("Higher in P",$M4)>0', style = up_style, type = "expression"
)
conditionalFormatting(
  wb, "All_DAR",
  cols = col_index["significance"], rows = numeric_rows,
  rule = 'SEARCH("Higher in U",$M4)>0', style = down_style, type = "expression"
)

freezePane(wb, "All_DAR", firstActiveRow = 4, firstActiveCol = 5)
setColWidths(
  wb, "All_DAR", cols = seq_len(ncol(all_dar)),
  widths = c(10, 14, 11, 12, 24, 18, 17, 12, 12, 12, 14, 14, 20)
)
setRowHeights(wb, "All_DAR", rows = 3, heights = 24)

saveWorkbook(wb, output_file, overwrite = TRUE)

cat(
  "Created:", normalizePath(output_file), "\n",
  "Rows in All_DAR:", nrow(all_dar), "\n",
  "Summary rows:", nrow(summary_df), "\n"
)
