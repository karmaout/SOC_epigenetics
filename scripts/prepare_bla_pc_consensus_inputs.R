#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: Rscript scripts/prepare_bla_pc_consensus_inputs.R ",
    "BLA_VGLUT1.rds PC_VGLUT1.rds output_directory"
  )
}

bla_path <- normalizePath(args[[1]], mustWork = TRUE)
pc_path <- normalizePath(args[[2]], mustWork = TRUE)
out_dir <- args[[3]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

remote_animals <- c(
  "1" = "02", "2" = "29", "3" = "79", "4" = "81",
  "5" = "82", "6" = "85", "7" = "89", "8" = "90",
  "9" = "91", "10" = "93", "11" = "94", "12" = "95"
)

extract_metadata <- function(obj, region) {
  md <- obj[[]]
  required <- c("library_id", "behavior_group")
  if (!all(required %in% colnames(md))) {
    stop(region, " object is missing: ",
         paste(setdiff(required, colnames(md)), collapse = ", "))
  }

  barcode <- rownames(md)
  suffix <- sub("^.*-", "", barcode)
  if (!all(suffix %in% names(remote_animals))) {
    stop(region, " has unexpected aggregate barcode suffixes")
  }

  data.frame(
    barcode = barcode,
    region = region,
    library_id = as.character(md$library_id),
    animal_id = unname(remote_animals[suffix]),
    behavior_group = as.character(md$behavior_group),
    aggregate_suffix = as.integer(suffix),
    stringsAsFactors = FALSE
  )
}

message("Loading BLA")
bla <- readRDS(bla_path)
bla_md <- extract_metadata(bla, "BLA")
bla_peaks <- granges(bla[["ATAC"]])

message("Loading PC")
pc <- readRDS(pc_path)
pc_md <- extract_metadata(pc, "PC")
pc_peaks <- granges(pc[["ATAC"]])

if (!identical(seqlevels(bla_peaks), seqlevels(pc_peaks))) {
  shared_seqlevels <- intersect(seqlevels(bla_peaks), seqlevels(pc_peaks))
  if (!length(shared_seqlevels)) stop("BLA and PC have no shared sequence levels")
  bla_peaks <- keepSeqlevels(bla_peaks, shared_seqlevels, pruning.mode = "coarse")
  pc_peaks <- keepSeqlevels(pc_peaks, shared_seqlevels, pruning.mode = "coarse")
}

consensus <- reduce(c(bla_peaks, pc_peaks), ignore.strand = TRUE)
consensus <- sort(consensus)
mcols(consensus)$detected_in_BLA <- countOverlaps(consensus, bla_peaks) > 0L
mcols(consensus)$detected_in_PC <- countOverlaps(consensus, pc_peaks) > 0L
mcols(consensus)$source <- ifelse(
  mcols(consensus)$detected_in_BLA & mcols(consensus)$detected_in_PC,
  "BLA_and_PC",
  ifelse(mcols(consensus)$detected_in_BLA, "BLA_only", "PC_only")
)

consensus_df <- data.frame(
  peak_id = paste0(seqnames(consensus), "-", start(consensus), "-", end(consensus)),
  chromosome = as.character(seqnames(consensus)),
  start_1based = start(consensus),
  end_1based = end(consensus),
  width = width(consensus),
  detected_in_BLA = mcols(consensus)$detected_in_BLA,
  detected_in_PC = mcols(consensus)$detected_in_PC,
  source = mcols(consensus)$source,
  stringsAsFactors = FALSE
)

bed_df <- consensus_df[, c("chromosome", "start_1based", "end_1based")]
bed_df$start_1based <- bed_df$start_1based - 1L
names(bed_df) <- c("chromosome", "start_0based", "end")

all_md <- rbind(bla_md, pc_md)
sample_md <- unique(
  all_md[, c(
    "region", "library_id", "animal_id",
    "behavior_group", "aggregate_suffix"
  )]
)
sample_md <- sample_md[
  order(sample_md$region, sample_md$aggregate_suffix),
  ,
  drop = FALSE
]
sample_md$sample_key <- paste(sample_md$region, sample_md$library_id, sep = "__")
sample_md$n_vglut1_cells <- as.integer(
  table(paste(all_md$region, all_md$library_id, sep = "__"))[sample_md$sample_key]
)

if (anyDuplicated(sample_md$sample_key)) stop("sample_key is not unique")
if (!all(table(sample_md$animal_id) == 2L)) {
  stop("Each animal must have exactly one BLA and one PC sample")
}
animal_regions <- table(sample_md$animal_id, sample_md$region)
if (!all(animal_regions == 1L)) {
  stop("Each animal must have one sample per region")
}
animal_groups <- tapply(
  sample_md$behavior_group,
  sample_md$animal_id,
  function(x) length(unique(x))
)
if (!all(animal_groups == 1L)) {
  stop("BLA and PC behavior groups do not agree within animal")
}

all_md$sample_key <- paste(all_md$region, all_md$library_id, sep = "__")
for (region in c("BLA", "PC")) {
  map <- all_md[all_md$region == region, c("barcode", "sample_key")]
  write.table(
    map,
    file.path(out_dir, paste0(region, "_barcode_to_sample.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
}

write.table(
  bed_df,
  file.path(out_dir, "BLA_PC_consensus_peaks.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)
write.table(
  consensus_df,
  file.path(out_dir, "BLA_PC_consensus_peak_provenance.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  all_md,
  file.path(out_dir, "BLA_PC_VGLUT1_cell_metadata.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  sample_md,
  file.path(out_dir, "BLA_PC_sample_metadata.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_lines <- c(
  paste("BLA_RDS", bla_path, sep = "\t"),
  paste("PC_RDS", pc_path, sep = "\t"),
  paste("BLA_cells", nrow(bla_md), sep = "\t"),
  paste("PC_cells", nrow(pc_md), sep = "\t"),
  paste("BLA_input_peaks", length(bla_peaks), sep = "\t"),
  paste("PC_input_peaks", length(pc_peaks), sep = "\t"),
  paste("consensus_peaks", length(consensus), sep = "\t"),
  paste("both_region_peaks", sum(consensus_df$source == "BLA_and_PC"), sep = "\t"),
  paste("BLA_only_peaks", sum(consensus_df$source == "BLA_only"), sep = "\t"),
  paste("PC_only_peaks", sum(consensus_df$source == "PC_only"), sep = "\t"),
  paste("median_peak_width", median(consensus_df$width), sep = "\t"),
  paste("max_peak_width", max(consensus_df$width), sep = "\t")
)
writeLines(summary_lines, file.path(out_dir, "consensus_input_summary.tsv"))

message("Prepared ", length(consensus), " consensus peaks in ", out_dir)
