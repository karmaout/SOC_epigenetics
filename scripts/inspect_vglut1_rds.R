#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript scripts/inspect_vglut1_rds.R /path/to/object.rds")
}

path <- normalizePath(args[[1]], mustWork = TRUE)
cat("FILE\t", path, "\n", sep = "")
obj <- readRDS(path)

cat("CLASS\t", paste(class(obj), collapse = ","), "\n", sep = "")
cat("DIM\t", nrow(obj), "\t", ncol(obj), "\n", sep = "")
cat("DEFAULT_ASSAY\t", DefaultAssay(obj), "\n", sep = "")
cat("ASSAYS\t", paste(Assays(obj), collapse = ","), "\n", sep = "")
cat("REDUCTIONS\t", paste(Reductions(obj), collapse = ","), "\n", sep = "")
cat("METADATA_COLUMNS\t", paste(colnames(obj[[]]), collapse = ","), "\n", sep = "")

for (assay_name in Assays(obj)) {
  assay <- obj[[assay_name]]
  cat(
    "ASSAY\t", assay_name,
    "\tclass=", paste(class(assay), collapse = ","),
    "\tdim=", nrow(assay), "x", ncol(assay),
    "\tlayers=", paste(Layers(assay), collapse = ","),
    "\n",
    sep = ""
  )
}

md <- obj[[]]
candidate_cols <- c(
  "behavior_group", "library_id", "orig.ident", "sample", "sample_id",
  "condition", "group", "treatment", "batch", "sex", "IEG1"
)
for (nm in intersect(candidate_cols, colnames(md))) {
  values <- md[[nm]]
  tab <- sort(table(values, useNA = "ifany"), decreasing = TRUE)
  cat("LEVELS\t", nm, "\t", paste(names(tab), as.integer(tab), sep = "=", collapse = ";"), "\n", sep = "")
}

joint_cols <- intersect(c("behavior_group", "library_id", "orig.ident", "sample", "sample_id"), colnames(md))
if (length(joint_cols) >= 2L) {
  cat("JOINT_COUNTS_BEGIN\t", paste(joint_cols, collapse = ","), "\n", sep = "")
  print(as.data.frame(table(md[, joint_cols, drop = FALSE]), responseName = "n_cells"), row.names = FALSE)
  cat("JOINT_COUNTS_END\n")
}

rm(obj, md)
gc()
