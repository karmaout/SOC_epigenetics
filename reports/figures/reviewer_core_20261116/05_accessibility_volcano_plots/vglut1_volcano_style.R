# Shared volcano-plot styling for the VGLUT1 DAR workflows.

vglut1_annotation_theme <- theme(
  plot.title = element_text(size = 24, face = "bold"),
  plot.subtitle = element_text(size = 17)
)

volcano_limits <- function(tables, fdr_cap = 50, padding = 1.08) {
  x_max <- max(vapply(
    tables,
    function(x) max(abs(x$logFC), na.rm = TRUE),
    numeric(1)
  ), na.rm = TRUE)
  y_max <- max(vapply(
    tables,
    function(x) {
      max(pmin(-log10(pmax(x$FDR, .Machine$double.xmin)), fdr_cap), na.rm = TRUE)
    },
    numeric(1)
  ), na.rm = TRUE)

  list(
    x = c(-max(1, x_max * padding), max(1, x_max * padding)),
    y = c(0, max(1.5, y_max * 1.12))
  )
}

make_vglut1_volcano <- function(
    tab, positive_label, negative_label, id_column, title, subtitle, x_label,
    fdr_cutoff = 0.05, lfc_cutoff = 0.5, limits = NULL,
    label_seed = 20260723) {
  tab$plot_y <- pmin(-log10(pmax(tab$FDR, .Machine$double.xmin)), 50)
  tab$status <- "Not significant"
  tab$status[
    tab$FDR < fdr_cutoff & tab$logFC >= lfc_cutoff
  ] <- positive_label
  tab$status[
    tab$FDR < fdr_cutoff & tab$logFC <= -lfc_cutoff
  ] <- negative_label
  tab$status <- factor(
    tab$status,
    levels = c(negative_label, "Not significant", positive_label)
  )

  tab$label <- ifelse(
    !is.na(tab$nearest_gene) & nzchar(tab$nearest_gene),
    tab$nearest_gene,
    tab[[id_column]]
  )
  select_direction_labels <- function(x, direction, n = 3L) {
    keep <- if (direction == "negative") x$logFC < 0 else x$logFC > 0
    candidates <- x[keep & !is.na(x$label) & nzchar(x$label), , drop = FALSE]
    candidates$has_gene_label <- (
      !is.na(candidates$nearest_gene) & nzchar(candidates$nearest_gene)
    )
    candidates <- candidates[order(
      candidates$status == "Not significant",
      !candidates$has_gene_label,
      candidates$PValue,
      -abs(candidates$logFC)
    ), , drop = FALSE]
    candidates <- candidates[!duplicated(candidates$label), , drop = FALSE]
    head(candidates, n)
  }
  labels <- rbind(
    select_direction_labels(tab, "negative"),
    select_direction_labels(tab, "positive")
  )

  if (is.null(limits)) limits <- volcano_limits(list(tab))
  colours <- c(
    setNames("#2C7BB6", negative_label),
    "Not significant" = "grey76",
    setNames("#D7191C", positive_label)
  )

  ggplot(tab, aes(logFC, plot_y, colour = status)) +
    geom_point(size = 2.4, alpha = 0.76) +
    geom_vline(
      xintercept = c(-lfc_cutoff, lfc_cutoff),
      linetype = "dashed", colour = "grey40", linewidth = 0.9
    ) +
    geom_hline(
      yintercept = -log10(fdr_cutoff),
      linetype = "dashed", colour = "grey40", linewidth = 0.9
    ) +
    ggrepel::geom_text_repel(
      data = labels,
      aes(label = label),
      size = 7,
      colour = "black",
      min.segment.length = 0,
      max.overlaps = Inf,
      max.time = 10,
      max.iter = 50000,
      force = 8,
      force_pull = 0.15,
      nudge_y = 0.18,
      ylim = c(0.15, NA),
      box.padding = 0.8,
      point.padding = 0.35,
      segment.size = 0.6,
      seed = label_seed
    ) +
    scale_colour_manual(values = colours, drop = FALSE) +
    labs(
      title = title,
      subtitle = subtitle,
      x = x_label,
      y = expression(-log[10](FDR)),
      colour = NULL
    ) +
    coord_cartesian(xlim = limits$x, ylim = limits$y, clip = "off") +
    theme_classic(base_size = 16) +
    theme(
      plot.title = element_text(face = "bold", size = 20),
      plot.subtitle = element_text(size = 15),
      axis.title = element_text(size = 17),
      axis.text = element_text(size = 14),
      legend.position = "bottom",
      legend.text = element_text(size = 13),
      legend.key.width = grid::unit(0.9, "lines"),
      plot.margin = margin(8, 12, 8, 8)
    )
}
