# Run from the project root. Optional argument: output directory.
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(edgeR)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "reports/figures/Fam111a_promoter"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Complete BGZF blocks from the published files, bracketing the locus in chr1 start order.
geo <- data.frame(region = c("BLA", "PC"), bytes = c("416667117-416903322", "307387119-307609715"),
                  sha = c("0526205cfb3c08adf02e94c5f0c0ee1cab0f30adb78e65909d0fd42aef258b17",
                          "6dd63f6c1121d4cb59b9d41633300ef5053babfe69c51536b4a38bcee0d3ba76"))
hits <- fread("reports/tables/Fam111a_acquisition_ATAC.tsv")
anchor <- hits[region == "BLA" & ChIPseeker_annotation == "Distal Intergenic", peak_mRatBN7_2_1based]
stopifnot(length(anchor) == 1L)
distal_bounds <- as.integer(strsplit(anchor, "-", fixed = TRUE)[[1]])
get_fragments <- function(source) {
  url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280826/suppl/GSE280826_%s_atac_fragments.tsv.gz", source$region)
  path <- tempfile(fileext = ".bgz")
  on.exit(unlink(path), add = TRUE)
  status <- system2("curl", c("--fail", "--silent", "--show-error", "--location", "--retry", "2",
                              "--max-time", "60", "--max-filesize", "300000", "--range", source$bytes,
                              "--output", shQuote(path), shQuote(url)))
  stopifnot(status == 0L, identical(digest::digest(file = path, algo = "sha256"), source$sha))
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  # Discard the boundary records, which can straddle the extracted gzip blocks.
  f <- fread(text = paste(lines[-c(1L, length(lines))], collapse = "\n"), header = FALSE,
             col.names = c("chrom", "start0", "end0", "barcode", "read_support"))
  stopifnot(all(f$chrom == 1), !is.unsorted(f$start0), all(f$end0 > f$start0))
  f
}

prepare_region <- function(source) {
  reg <- source$region
  name <- if (reg == "PC") "pPC" else reg
  obj <- readRDS(file.path("data", "rds", paste0(reg, "_VGLUT1.rds")))
  raw <- GetAssayData(obj, assay = "ATAC", layer = "counts")
  meta <- obj[[]]
  qc <- fread(file.path("results/VGLUT1_DAR/qc", paste0(reg, "_sample_summary.tsv")))
  ids <- qc$library_id
  sample_id <- match(meta$library_id, ids)
  stopifnot(identical(colnames(raw), rownames(meta)), all(meta$VGLUT1_flag), !anyNA(sample_id),
            all(qc$behavior_group[sample_id] == meta$behavior_group), all(table(qc$behavior_group) == 3L),
            all(tabulate(sample_id, length(ids)) == qc$n_cells))
  membership <- sparseMatrix(i = seq_len(ncol(raw)), j = sample_id, x = 1,
                             dims = c(ncol(raw), length(ids)), dimnames = list(colnames(raw), ids))
  counts <- as.matrix(raw %*% membership)
  stopifnot(all(colSums(counts) == qc$total_atac_counts))
  # One four-group normalization per region gives all four groups a common plotting scale.
  y <- DGEList(counts, group = factor(qc$behavior_group))
  keep <- filterByExpr(y, group = y$samples$group, min.count = 10, min.total.count = 15)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  eff <- y$samples$lib.size * y$samples$norm.factors

  ann <- fread(file.path("results/reviewer_revision_20261108/inputs",
                         paste0(reg, "_VGLUT1_ATAC_peaks_ChIPseeker_annotation_wGroups.csv")))
  peaks <- ann[SYMBOL == "Fam111a" & startsWith(annotation, "Promoter")][order(start)]
  tss <- unique(peaks$geneStart)
  stopifnot(nrow(peaks) == 2L, identical(tss, 209640953L), all(peaks$geneStrand == 1L),
            all(peaks$seqnames == 1), all(peaks$transcriptId == "ENSRNOT00000016152"),
            peaks$start[1] <= tss, peaks$end[1] >= tss, peaks$start[2] > tss,
            all(peaks$peak_id %in% rownames(y)))
  peaks[, site := c("TSS peak", "Downstream peak")]
  # Use each region's own called peak overlapping the significant BLA intergenic interval.
  distal <- ann[seqnames == distal_bounds[1] & start < distal_bounds[3] & end > distal_bounds[2]]
  stopifnot(nrow(distal) == 1L, distal$annotation == "Distal Intergenic",
            distal$peak_id %in% rownames(y), reg != "BLA" || distal$peak_id == anchor)
  distal[, site := "Distal intergenic"]
  peaks <- rbind(peaks, distal)
  windows <- c(Promoter = -2000L, Distal = 17000L)
  bins <- 50L
  width <- 100L
  offsets <- ifelse(peaks$site == "Distal intergenic", windows["Distal"], windows["Promoter"])
  stopifnot(all(peaks$start >= tss + offsets), all(peaks$end <= tss + offsets + bins * width))
  max_length <- 10000L
  f <- get_fragments(source)
  stopifnot(min(f$start0) < tss + min(windows) - max_length - 1L,
            max(f$start0) > tss + max(windows) + bins * width)
  f[, cell := match(barcode, rownames(meta))]
  f <- f[!is.na(cell) & end0 - start0 <= max_length]
  cuts0 <- c(f$start0, f$end0)  # Both adjusted fragment boundaries are insertion sites.
  positions <- cuts0 + 1L       # Report bins on the 1-based genomic axis.
  cells <- rep(f$cell, 2L)
  tracks <- rbindlist(lapply(windows, function(offset) {
    window_start <- tss + offset
    bin <- (positions - window_start) %/% width + 1L
    valid <- bin >= 1L & bin <= bins
    total <- tabulate(bin[valid] + bins * (sample_id[cells[valid]] - 1L), nbins = bins * length(ids))
    d <- data.table(region = name, library_id = rep(ids, each = bins),
                    condition = rep(qc$behavior_group, each = bins), bin = rep(seq_len(bins), length(ids)),
                    insertion_count = total, effective_library_size = rep(eff, each = bins))
    d[, `:=`(start_1based = window_start + (bin - 1L) * width, end_1based = window_start + bin * width - 1L,
            start_from_TSS = offset + (bin - 1L) * width, insertion_CPM = 1e6 * insertion_count / effective_library_size)]
    d
  }), idcol = "window")
  stopifnot(all(tracks[, sum(insertion_count), by = .(library_id, window)]$V1 > 0))

  values <- rbindlist(lapply(seq_len(nrow(peaks)), function(i) {
    peak_id <- peaks$peak_id[i]
    # Compare the original Cell Ranger peak identifiers as BED half-open intervals.
    inside <- cuts0 >= peaks$start[i] & cuts0 < peaks$end[i]
    recounted_cells <- tabulate(cells[inside], nbins = ncol(raw))
    stopifnot(identical(recounted_cells, as.integer(raw[peak_id, ])))
    data.table(region = name, site = peaks$site[i], peak = peak_id, library_id = ids,
               condition = qc$behavior_group, nuclei = qc$n_cells, peak_count = as.integer(counts[peak_id, ]),
               fragment_recount = tabulate(sample_id[cells[inside]], nbins = length(ids)),
               effective_library_size = eff, peak_CPM = 1e6 * counts[peak_id, ] / eff)
  }))
  tests <- rbindlist(lapply(c("acquisition", "retrieval"), function(phase) {
    d <- fread(file.path("results/VGLUT1_DAR/tables", paste0(reg, "_", phase, "_DAR.tsv")))
    d <- d[match(peaks$peak_id, peak)]
    stopifnot(identical(d$peak, peaks$peak_id))
    data.table(region = name, site = peaks$site, peak = d$peak, TSS_1based = tss,
               start_1based = peaks$start, end_1based = peaks$end,
               contrast = phase, numerator = d$numerator, denominator = d$denominator,
               log2FC = d$logFC, FDR = d$FDR, ChIPseeker_annotation = peaks$annotation,
               ChIPseeker_gene = peaks$SYMBOL)
  }))
  list(tracks = tracks, values = values, tests = tests)
}

results <- lapply(seq_len(nrow(geo)), function(i) prepare_region(geo[i, ]))
extract <- function(name) rbindlist(lapply(results, `[[`, name))
tracks <- extract("tracks")
values <- extract("values")
tests <- extract("tests")
significant <- tests[FDR < .05 & abs(log2FC) >= .5]
stopifnot(nrow(tracks) == 2400L, nrow(values) == 72L, nrow(tests) == 12L,
          all(values$peak_count == values$fragment_recount),
          nrow(significant) == 3L, all(significant$contrast == "acquisition"),
          setequal(significant$peak, hits$peak_mRatBN7_2_1based),
          all(values[, .N, by = .(region, site, condition)]$N == 3L))
fwrite(tracks, file.path(out, "animal_insertion_profiles.tsv"), sep = "\t")
fwrite(values, file.path(out, "animal_peak_accessibility.tsv"), sep = "\t")
fwrite(tests, file.path(out, "peak_statistics.tsv"), sep = "\t")
