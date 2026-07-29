#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[[1]] else "results/BLA_PC_consensus_DAR"

matrix_file <- file.path(base_dir, "matrix", "BLA_PC_consensus_pseudobulk_counts.rds")
result_file <- file.path(base_dir, "tables", "acquisition_interaction_DAR.tsv.gz")
plot_dir <- file.path(base_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(matrix_file)
res <- read.delim(result_file, check.names = FALSE)
hits <- res[res$FDR < 0.05 & abs(res$logFC) >= 0.5, , drop = FALSE]
if (nrow(hits) == 0L) {
  stop("No significant acquisition interaction peaks found.")
}

counts <- x$counts
meta <- as.data.frame(x$sample_metadata)
stopifnot(identical(colnames(counts), meta$sample_key))

y <- DGEList(counts = counts)
y <- calcNormFactors(y)
log_cpm <- cpm(y, log = TRUE, prior.count = 2)

keep_samples <- meta$behavior_group %in% c("P_A", "U_A")
meta_acq <- meta[keep_samples, , drop = FALSE]
log_cpm_acq <- log_cpm[hits$peak_id, keep_samples, drop = FALSE]

long <- do.call(
  rbind,
  lapply(seq_len(nrow(hits)), function(i) {
    data.frame(
      peak_id = hits$peak_id[[i]],
      FDR = hits$FDR[[i]],
      animal_id = meta_acq$animal_id,
      behavior_group = meta_acq$behavior_group,
      region = meta_acq$region,
      logCPM = as.numeric(log_cpm_acq[i, ]),
      stringsAsFactors = FALSE
    )
  })
)

wide <- reshape(
  long,
  idvar = c("peak_id", "FDR", "animal_id", "behavior_group"),
  timevar = "region",
  direction = "wide"
)
wide$delta_BLA_minus_PC <- wide$logCPM.BLA - wide$logCPM.PC
wide$behavior_group <- factor(
  wide$behavior_group,
  levels = c("P_A", "U_A"),
  labels = c("Paired acquisition", "Unpaired acquisition")
)
wide$facet_label <- sprintf("%s\nFDR = %.3g", wide$peak_id, wide$FDR)

write.table(
  wide[, c("peak_id", "FDR", "animal_id", "behavior_group", "logCPM.BLA",
           "logCPM.PC", "delta_BLA_minus_PC")],
  file.path(base_dir, "qc", "acquisition_interaction_peak_logCPM.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

p <- ggplot(
  wide,
  aes(x = behavior_group, y = delta_BLA_minus_PC, color = behavior_group)
) +
  geom_hline(yintercept = 0, color = "grey55", linetype = "dashed", linewidth = 0.6) +
  geom_point(size = 3.2, position = position_jitter(width = 0.06, height = 0)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.8) +
  facet_wrap(~facet_label, scales = "free_y") +
  scale_color_manual(values = c("#D95F02", "#1B9E77"), guide = "none") +
  labs(
    title = "Acquisition interaction peaks across matched animals",
    subtitle = "Each point is one animal; values are TMM-normalized log2 CPM differences",
    x = NULL,
    y = "BLA - PC accessibility (log2 CPM)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.background = element_rect(fill = "grey95", color = "grey75"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 12, hjust = 1)
  )

ggsave(
  file.path(plot_dir, "acquisition_interaction_peak_differences.png"),
  p, width = 9.5, height = 5.3, dpi = 220
)
ggsave(
  file.path(plot_dir, "acquisition_interaction_peak_differences.pdf"),
  p, width = 9.5, height = 5.3
)

message("Wrote acquisition interaction diagnostic for ", nrow(hits), " peaks.")
