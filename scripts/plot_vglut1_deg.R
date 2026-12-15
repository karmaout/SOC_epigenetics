#!/usr/bin/env Rscript
# Redraw the matched RNA volcano plots from the animal-level edgeR result tables.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})
source("scripts/vglut1_volcano_style.R")
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else "results/VGLUT1_DEG"
out <- file.path(root, "plots")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

counts <- fread(file.path(root, "DEG_summary.tsv"))
tables <- lapply(seq_len(nrow(counts)), function(i) {
  meta <- counts[i]
  stem <- paste(meta$region, gsub(" ", "_", meta$contrast, fixed = TRUE), sep = "_")
  d <- fread(file.path(root, "tables", paste0(stem, ".tsv")))
  stopifnot(nrow(d) == meta$genes_tested, !anyDuplicated(d$gene), all(d$region == meta$region),
            all(d$contrast == meta$contrast), sum(d$DEG_status == "Up") == meta$up,
            sum(d$DEG_status == "Down") == meta$down)
  d
})
shared <- volcano_limits(tables)
raw_top <- 1.12 * max(vapply(tables, function(d) max(-log10(d$PValue)), numeric(1)))
colours <- c(Down = "#2C7BB6", "Not DEG" = "#8B9295", Up = "#D7191C")
key <- "Blue and red meet BH FDR < 0.05 and |log2 fold change| >= 0.5. The open circle marks Fam111a."
theme_figure <- theme(plot.title = element_text(face = "bold", size = 19),
                      plot.subtitle = element_text(size = 11, margin = margin(b = 5)),
                      plot.caption = element_text(hjust = 0, size = 9, colour = "#37424A"),
                      plot.margin = margin(11, 16, 12, 14))

volcano <- function(i, statistic) {
  d <- copy(tables[[i]])
  n <- counts[i]
  ymax <- if (statistic == "FDR") shared$y[2] else raw_top
  d[, y := -log10(pmax(get(statistic), .Machine$double.xmin))]
  hits <- d[DEG_status != "Not DEG"][order(PValue, gene)]
  labels <- hits[, head(.SD, 3L), by = DEG_status]
  p <- ggplot(d, aes(logFC, y)) +
    geom_vline(xintercept = c(-.5, .5), linetype = "dashed", linewidth = .36, colour = "#7B8186") +
    geom_point(aes(colour = DEG_status), size = .69, alpha = .43, show.legend = TRUE) +
    geom_point(data = hits, aes(colour = DEG_status), size = .89, alpha = .82, show.legend = FALSE) +
    geom_point(data = d[gene == "Fam111a"], shape = 1, colour = "#20272C", size = 2.9, stroke = .65) +
    geom_text_repel(data = labels, aes(label = gene), size = 3, colour = "#20272C",
                    nudge_x = ifelse(labels$logFC < 0, -.65, .65), nudge_y = .055 * ymax,
                    seed = 71, min.segment.length = 0, max.overlaps = Inf, box.padding = .38,
                    point.padding = .15, segment.size = .25, segment.color = "#59646B",
                    ylim = c(.06 * ymax, ymax)) +
    scale_colour_manual(NULL, values = colours, limits = names(colours), drop = FALSE,
                        labels = c("Down in paired", "Other tested genes", "Up in paired")) +
    guides(colour = guide_legend(override.aes = list(size = 2.7, alpha = 1))) +
    coord_cartesian(xlim = shared$x, ylim = c(-.035 * ymax, ymax), expand = FALSE) +
    labs(title = paste(n$region, n$contrast, sep = "   "),
         subtitle = sprintf("%s genes tested     %s up   /   %s down",
                            format(n$genes_tested, big.mark = ",", trim = TRUE), n$up, n$down),
         x = expression(log[2]~"fold change (paired / unpaired)"),
         y = if (statistic == "FDR") expression(-log[10]("BH FDR")) else expression(-log[10]("raw P"))) +
    theme_classic(base_size = 11.5) +
    theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 9.5),
          axis.line = element_line(linewidth = .35), legend.position = "bottom",
          legend.text = element_text(size = 10), plot.caption = element_text(size = 9, hjust = 0),
          plot.margin = margin(8, 12, 6, 8))
  if (statistic == "FDR") p <- p + geom_hline(yintercept = -log10(.05), linetype = "dashed",
                                              linewidth = .36, colour = "#7B8186")
  p
}

save_pair <- function(p, stem, width, height) {
  ggsave(file.path(out, paste0(stem, ".png")), p, width = width, height = height, dpi = 300,
         device = ragg::agg_png, bg = "white")
  ggsave(file.path(out, paste0(stem, ".pdf")), p, width = width, height = height,
         device = grDevices::pdf, useDingbats = FALSE, bg = "white")
}

for (statistic in c("FDR", "PValue")) {
  panels <- lapply(seq_along(tables), volcano, statistic = statistic)
  if (statistic == "FDR") {
    for (i in seq_along(panels)) {
      name <- paste(counts$region[i], gsub(" ", "_", counts$contrast[i], fixed = TRUE), "DEG_volcano", sep = "_")
      save_pair(panels[[i]] + labs(caption = key), name, 7.5, 5.4)
    }
  }
  view <- if (statistic == "FDR") "BH-adjusted P values" else "Unadjusted P values"
  grid <- wrap_plots(panels, ncol = 2, guides = "collect") +
    plot_annotation(title = "Differential gene expression in VGLUT1 neurons",
                    subtitle = paste(view, "  |  Three independent animals per condition in each region"),
                    caption = key, theme = theme_figure) & theme(legend.position = "bottom")
  name <- if (statistic == "FDR") "VGLUT1_DEG_volcano_FDR" else "VGLUT1_DEG_volcano_raw_P"
  save_pair(grid, name, 11.3, 8.8)
}
