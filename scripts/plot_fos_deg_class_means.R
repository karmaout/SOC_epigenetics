#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
out <- if (length(args)) args[[1]] else "reports/figures/reviewer_core_20261116"
tables <- file.path(out, "source_tables")
figures <- file.path(out, "01_Fos_positive_vs_negative_accessibility")
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
x <- fread(file.path(tables, "accessibility_by_gene_set_and_animal.tsv"))
x <- x[contrast == "PR_FosPositive_vs_FosNegative"]
x[region == "PC", region := "pPC"]
keys <- c("region", "scope", "fos", "library_id")
classes <- c("Upregulated", "Downregulated")
peak_sets <- c("promoter", "all_linked_peaks")
fos_order <- c("Fos_positive", "Fos_negative")
stopifnot(setequal(x$region, c("BLA", "pPC")), all(x$behavior_group == "P_R"),
          setequal(x$category, c(classes, "Non-DEG")), all(is.finite(x$mean_peak_CPM)),
          !anyDuplicated(x, by = c(keys, "category")), all(x$n_genes > 0),
          all(x[, .N, by = .(region, scope, fos, category)]$N == 3L))

# Weight the two disjoint RNA classes by mapped gene count so each gene contributes equally.
all_deg <- x[category %in% classes,
             .(category = "DEG", n_cells = unique(n_cells), n_genes = sum(n_genes),
               mean_peak_CPM = weighted.mean(mean_peak_CPM, n_genes)), by = keys]
pooled <- rbind(all_deg, x[category == "Non-DEG", names(all_deg), with = FALSE])
pooled <- pooled[order(match(scope, peak_sets), region, match(fos, fos_order), category, library_id)]
stopifnot(nrow(pooled) == 48L, !anyDuplicated(pooled, by = c(keys, "category")),
          all(pooled[, .N, by = .(region, scope, fos, category)]$N == 3L))
fwrite(pooled, file.path(tables, "F02_pooled_DEG_accessibility_by_animal.tsv"), sep = "\t")

ref <- x[category == "Non-DEG", .(region, scope, fos, library_id, nonDEG_CPM = mean_peak_CPM,
                                    nonDEG_genes = n_genes)]
cases <- rbind(x[category %in% classes, names(all_deg), with = FALSE], all_deg)
pairs <- merge(cases, ref, by = keys)
stopifnot(nrow(pairs) == nrow(cases),
          setequal(ref$fos, c("Fos_negative", "Fos_positive")),
          all(ref[, .N, by = .(region, scope, library_id)]$N == 2L))

signflip_p <- function(differences) {
  stopifnot(length(differences) == 3L, all(is.finite(differences)))
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(differences))))
  permuted <- abs(drop(signs %*% differences))
  mean(permuted >= abs(sum(differences)) - 1e-12)
}
pairs[, difference_CPM := mean_peak_CPM - nonDEG_CPM]
effects <- pairs[, {
  list(animals_with_DEGs = .N, DEG_genes = unique(n_genes), mean_DEG_CPM = mean(mean_peak_CPM),
       DEG_minus_nonDEG_CPM = mean(difference_CPM), P_two_sided_signflip = signflip_p(difference_CPM))
}, by = .(region, scope, fos, category)]
base <- ref[, .(animals = .N, nonDEG_genes = unique(nonDEG_genes),
                mean_nonDEG_CPM = mean(nonDEG_CPM)), by = .(region, scope, fos)]
grid <- base[, .(category = c(classes, "DEG")), by = names(base)]
stats <- merge(grid, effects, by = c("region", "scope", "fos", "category"), all.x = TRUE)
stats[is.na(animals_with_DEGs), `:=`(animals_with_DEGs = 0L, DEG_genes = 0L)]
stats[!is.na(P_two_sided_signflip), FDR_BH_within_scope := p.adjust(P_two_sided_signflip, "BH"),
      by = .(scope, pooled_DEGs = category == "DEG")]
setcolorder(stats, c("region", "scope", "fos", "category", "animals", "animals_with_DEGs", "DEG_genes",
                     "nonDEG_genes", "mean_DEG_CPM", "mean_nonDEG_CPM", "DEG_minus_nonDEG_CPM"))
stats <- stats[order(match(scope, c("promoter", "all_linked_peaks")), region, fos, match(category, classes))]
stopifnot(nrow(stats) == 24L, all(stats$animals == 3L),
          stats[animals_with_DEGs > 0, all(abs(mean_DEG_CPM - mean_nonDEG_CPM - DEG_minus_nonDEG_CPM) < 1e-10)])
fwrite(stats[category %in% classes], file.path(tables, "F02_direct_DEG_vs_nonDEG_CPM.tsv"), sep = "\t", na = "NA")
pooled_stats <- stats[category == "DEG"][order(match(scope, peak_sets), region, match(fos, fos_order))]
fwrite(pooled_stats, file.path(tables, "F02_pooled_DEG_vs_nonDEG_by_Fos.tsv"), sep = "\t", na = "NA")

# Each animal contributes two Fos populations but only one independent contrast to each regional test.
animal <- dcast(pairs, region + scope + category + library_id ~ fos, value.var = "difference_CPM")
stopifnot(all(complete.cases(animal)), all(animal[, .N, by = .(region, scope, category)]$N == 3L))
tests <- animal[, {
  combined <- (Fos_negative + Fos_positive) / 2
  interaction <- Fos_positive - Fos_negative
  list(DEG_minus_nonDEG_CPM = mean(combined), P_regional = signflip_p(combined),
       Fos_by_class_difference_CPM = mean(interaction), P_Fos_by_class = signflip_p(interaction))
}, by = .(region, scope, category)]
regional <- stats[, .(animals = unique(animals), animals_with_DEGs = unique(animals_with_DEGs),
                      DEG_genes = unique(DEG_genes), nonDEG_genes = unique(nonDEG_genes),
                      mean_DEG_CPM_equal_Fos = mean(mean_DEG_CPM), mean_nonDEG_CPM_equal_Fos = mean(mean_nonDEG_CPM),
                      Fos_negative_difference_CPM = DEG_minus_nonDEG_CPM[fos == "Fos_negative"],
                      Fos_positive_difference_CPM = DEG_minus_nonDEG_CPM[fos == "Fos_positive"],
                      P_within_Fos_negative = P_two_sided_signflip[fos == "Fos_negative"],
                      P_within_Fos_positive = P_two_sided_signflip[fos == "Fos_positive"]),
                  by = .(region, scope, category)]
regional <- merge(regional, tests, by = c("region", "scope", "category"), all.x = TRUE)
regional[animals_with_DEGs > 0, `:=`(FDR_BH_regional = p.adjust(P_regional, "BH"),
                                     FDR_BH_Fos_by_class = p.adjust(P_Fos_by_class, "BH")),
         by = .(scope, pooled_DEGs = category == "DEG")]
regional <- regional[order(match(scope, c("promoter", "all_linked_peaks")), region, match(category, classes))]
stopifnot(nrow(regional) == 12L, regional[animals_with_DEGs > 0, all(
  abs(mean_DEG_CPM_equal_Fos - mean_nonDEG_CPM_equal_Fos - DEG_minus_nonDEG_CPM) < 1e-10 &
  abs(Fos_positive_difference_CPM - Fos_negative_difference_CPM - Fos_by_class_difference_CPM) < 1e-10)])
pooled_regional <- regional[category == "DEG"]
fwrite(pooled_regional, file.path(tables, "F02_pooled_DEG_regional_tests.tsv"), sep = "\t", na = "NA")
regional <- regional[category %in% classes]
fwrite(regional, file.path(tables, "F02_regional_DEG_vs_nonDEG_tests.tsv"), sep = "\t", na = "NA")

class_labels <- c("Upregulated", "Non-DEG", "Downregulated")
x[, xpos := match(category, class_labels) + ifelse(fos == "Fos_negative", -.16, .16)]
x[, point_x := xpos + .055 * (frank(mean_peak_CPM, ties.method = "first") - 2),
  by = .(region, scope, fos, category)]
means <- x[, .(mean_CPM = mean(mean_peak_CPM)), by = .(region, scope, fos, xpos)]
panel_max <- x[, .(peak_max = max(mean_peak_CPM)), by = scope]
annotations <- merge(regional, panel_max, by = "scope")
absent <- annotations[animals_with_DEGs == 0L, .(region, scope, xpos = match(category, class_labels),
                    label_y = .45 * peak_max, label = paste("No", tolower(category), "\nRNA genes"))]
brackets <- annotations[animals_with_DEGs > 0]
brackets[, `:=`(left = ifelse(category == "Upregulated", 1, 2.04),
                right = ifelse(category == "Upregulated", 1.96, 3),
                height = 1.08 * peak_max, tick = .025 * peak_max,
                regional_label = sprintf("Regional P = %.2f", P_regional),
                fos_label = sprintf("Fos- %.2f    Fos+ %.2f", P_within_Fos_negative, P_within_Fos_positive))]
segments <- rbindlist(list(brackets[, .(region, scope, x1 = left, x2 = right, y1 = height, y2 = height)],
                           brackets[, .(region, scope, x1 = left, x2 = left, y1 = height - tick, y2 = height)],
                           brackets[, .(region, scope, x1 = right, x2 = right, y1 = height - tick, y2 = height)]))
facet_labels <- labeller(scope = c(promoter = "Promoter peaks", all_linked_peaks = "All assigned peaks"))
for (dt in list(x, means, absent, brackets, segments)) {
  set(dt, j = "scope", value = factor(dt$scope, levels = c("promoter", "all_linked_peaks")))
}
p <- ggplot() +
  geom_errorbar(data = means, aes(xpos, ymin = mean_CPM, ymax = mean_CPM),
                width = .28, linewidth = .75, colour = "#25343c") +
  geom_point(data = x, aes(point_x, mean_peak_CPM, colour = fos, shape = n_cells == 1L),
             size = 2.5, stroke = .95) +
  geom_text(data = absent, aes(xpos, label_y, label = label), colour = "#555e63", size = 3.1) +
  geom_segment(data = segments, aes(x1, y1, xend = x2, yend = y2), colour = "#47545b", linewidth = .38) +
  geom_text(data = brackets, aes((left + right) / 2, 1.21 * peak_max, label = regional_label),
            fontface = "bold", size = 3.45, colour = "#25343c") +
  geom_text(data = brackets, aes((left + right) / 2, 1.135 * peak_max, label = fos_label),
            size = 3, colour = "#47545b") +
  facet_grid(scope ~ region, scales = "free_y", labeller = facet_labels) +
  scale_x_continuous(breaks = 1:3, labels = c("Upregulated", "Non-DEG", "Downregulated"), limits = c(.55, 3.45)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(.025, .06))) +
  scale_colour_manual(name = NULL, values = c(Fos_negative = "#667c91", Fos_positive = "#bf4c3b"),
                      labels = c(Fos_negative = "Fos-negative", Fos_positive = "Fos-positive")) +
  scale_shape_manual(values = c("FALSE" = 15, "TRUE" = 0), guide = "none") +
  guides(colour = guide_legend(override.aes = list(shape = 15))) +
  labs(title = "Mean chromatin accessibility by RNA gene class",
       subtitle = "RNA classes defined by Fos-positive versus Fos-negative VGLUT1 neurons during paired retrieval",
       x = "RNA gene class", y = "Mean ATAC accessibility (TMM-adjusted CPM)",
       caption = paste("Brackets compare each DEG class with non-DEGs by an exact two-sided sign-flip test. All plotted P values are unadjusted.",
                       "Regional tests weight both Fos groups equally within each animal. The second line gives the P value within each Fos group.",
                       "Squares show animals (n = 3 per region). Short bars show group means. Open squares mark 02BLA in the Fos-positive group (one nucleus).",
                       sep = "\n")) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "#f0f3f4", colour = "#adb6ba"),
        strip.text = element_text(face = "bold", size = 10), axis.title.x = element_text(margin = margin(t = 6)),
        plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 9),
        plot.margin = margin(9, 13, 8, 9))
built <- ggplot_build(p)
stopifnot(isTRUE(all.equal(sort(built$data[[2]]$y), sort(x$mean_peak_CPM))),
          isTRUE(all.equal(sort(built$data[[1]]$ymin), sort(means$mean_CPM))),
          nrow(built$data[[3]]) == nrow(absent), nrow(built$layout$layout) == 4L,
          identical(sort(built$data[[5]]$label), sort(brackets$regional_label)),
          identical(sort(built$data[[6]]$label), sort(brackets$fos_label)))
save_chart <- function(plot, stem) {
  ggsave(paste0(stem, ".pdf"), plot, width = 11, height = 7.4, useDingbats = FALSE, timestamp = FALSE)
  ggsave(paste0(stem, ".png"), plot, width = 11, height = 7.4, dpi = 200, bg = "white")
}
direction_folder <- file.path(figures, "by_DEG_direction")
dir.create(direction_folder, showWarnings = FALSE)
save_chart(p, file.path(direction_folder, "F02_PR_accessibility_by_DEG_direction"))

# Each class occupies the same x-axis position in both regions, including an empty RNA class.
plot_fos_columns <- function(observations, comparisons, regional_tests, split_deg) {
  points <- copy(observations)
  points[, scope := as.character(scope)]
  offsets <- if (split_deg) c(Upregulated = -.265, Downregulated = 0, "Non-DEG" = .265) else c(DEG = -.19, "Non-DEG" = .19)
  points[, xpos := match(fos, fos_order) + unname(offsets[category])]
  spread <- if (split_deg) .034 else .042
  points[, point_x := xpos + spread * (frank(mean_peak_CPM, ties.method = "first") - 2),
         by = .(region, scope, fos, category)]
  bars <- points[, .(mean_CPM = mean(mean_peak_CPM)), by = .(region, scope, fos, category, xpos)]
  maxima <- points[, .(top = max(mean_peak_CPM)), by = scope]

  within <- merge(comparisons[animals_with_DEGs > 0], maxima, by = "scope")
  within[, center := match(fos, fos_order)]
  within[, level := ifelse(category == "Upregulated" & any(category == "Downregulated"), 1.23, 1.06),
         by = .(region, scope, fos)]
  within[, left := center + unname(offsets[category])]
  within[, right := center + unname(offsets["Non-DEG"])]
  within[, label := sprintf("P = %.2f", P_two_sided_signflip)]
  missing <- merge(comparisons[animals_with_DEGs == 0L], maxima, by = "scope")
  missing[, xpos := match(fos, fos_order) + unname(offsets[category])]

  if (split_deg) {
    reg <- regional_tests[animals_with_DEGs > 0][order(match(category, classes)), .(
      label = paste0("Regional tests     ", paste(ifelse(category == "Upregulated", "Up", "Down"), "P =",
                                            sprintf("%.2f", P_regional), collapse = "     "))), by = .(region, scope)]
    reg_level <- 1.38
    breaks <- rep(1:2, each = 3) + rep(unname(offsets), 2)
    axis_labels <- c("Up\n", "Down\nFos+", "Non-DEG\n", "Up\n", "Down\nFos-", "Non-DEG\n")
    fills <- c(Upregulated = "#d79883", Downregulated = "#93aec8", "Non-DEG" = "#dce2e5")
    title <- "Chromatin accessibility by DEG direction and Fos status"
    subtitle <- "Up and Down denote DEGs from the Fos+ versus Fos- RNA comparison in VGLUT1 neurons during paired retrieval."
    note <- "Brackets compare each DEG class with non-DEGs within the same Fos group. BLA had no downregulated RNA DEGs."
  } else {
    reg <- regional_tests[, .(region, scope, label = sprintf("Regional P = %.2f", P_regional))]
    reg_level <- 1.22
    breaks <- c(.81, 1, 1.19, 1.81, 2, 2.19)
    axis_labels <- c("DEG\n", "\nFos+", "Non-DEG\n", "DEG\n", "\nFos-", "Non-DEG\n")
    fills <- c(DEG = "#93b8ba", "Non-DEG" = "#dce2e5")
    title <- "Chromatin accessibility of DEGs and non-DEGs by Fos status"
    subtitle <- "VGLUT1 neurons during paired retrieval. The DEG group pools both directions of the Fos+ versus Fos- RNA comparison."
    note <- "Brackets compare DEG with non-DEG within each Fos group. Regional tests give Fos+ and Fos- equal weight within each animal."
  }
  reg <- merge(reg, maxima, by = "scope")
  for (dt in list(points, bars, within, reg, missing)) {
    set(dt, j = "scope", value = factor(dt$scope, levels = peak_sets))
  }
  chart <- ggplot() +
    geom_col(data = bars, aes(xpos, mean_CPM, fill = category), width = if (split_deg) .21 else .30,
             colour = "#65747a", linewidth = .30) +
    geom_point(data = points, aes(point_x, mean_peak_CPM, shape = n_cells == 1L),
               colour = "#22333b", size = 2.35, stroke = .9) +
    geom_segment(data = within, aes(x = left, xend = right, y = level * top, yend = level * top),
                 colour = "#46545c", linewidth = .4) +
    geom_segment(data = within, aes(x = left, xend = left, y = (level - .025) * top, yend = level * top),
                 colour = "#46545c", linewidth = .4) +
    geom_segment(data = within, aes(x = right, xend = right, y = (level - .025) * top, yend = level * top),
                 colour = "#46545c", linewidth = .4) +
    geom_text(data = within, aes((left + right) / 2, (level + .045) * top, label = label), size = 3.45) +
    geom_text(data = reg, aes(1.5, reg_level * top, label = label), size = 3.35, colour = "#45535b") +
    facet_grid(scope ~ region, scales = "free_y", labeller = facet_labels) +
    scale_x_continuous(breaks = breaks, labels = axis_labels, limits = c(.46, 2.54), expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .065))) +
    scale_fill_manual(values = fills, guide = "none") +
    scale_shape_manual(values = c("FALSE" = 15, "TRUE" = 0), guide = "none") +
    labs(title = title, subtitle = subtitle, x = "Fos status", y = "Mean ATAC accessibility (TMM-adjusted CPM)",
         caption = paste("Bars show the mean of three animals. Squares show individual animals. Open squares mark 02BLA (one Fos+ nucleus).",
                         note, if (split_deg) "Regional tests weight Fos+ and Fos- equally within each animal. All P values are exact, two-sided and unadjusted."
                         else "P values are from exact two-sided sign-flip tests, before adjustment for multiple comparisons.", sep = "\n")) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(),
          strip.background = element_rect(fill = "#f0f3f4", colour = "#adb6ba"), strip.text = element_text(face = "bold", size = 10),
          axis.text.x = element_text(size = 10.5, lineheight = 1.2), axis.title.x = element_text(margin = margin(t = 5)),
          plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 9),
          plot.margin = margin(9, 13, 8, 9))
  if (nrow(missing)) {
    chart <- chart + geom_text(data = missing, aes(xpos, .18 * top), label = "0 genes",
                               colour = "#566268", size = 3.1)
  }
  # An empty slot is labelled separately and must never produce a zero-height bar.
  slots <- rbind(bars[, .(region, scope, fos, category, xpos)], missing[, .(region, scope, fos, category, xpos)])
  expected <- paste(rep(names(offsets), 2), rep(fos_order, each = length(offsets)))
  layers <- ggplot_build(chart)$data
  stopifnot(all(slots[order(xpos), .(correct = identical(paste(category, fos), expected)), by = .(region, scope)]$correct),
            isTRUE(all.equal(sort(layers[[1]]$y), sort(bars$mean_CPM))),
            isTRUE(all.equal(sort(layers[[2]]$y), sort(points$mean_peak_CPM))),
            identical(sort(layers[[6]]$label), sort(within$label)), identical(sort(layers[[7]]$label), sort(reg$label)))
  if (split_deg) {
    stopifnot(nrow(bars) == 20L, nrow(points) == 60L, nrow(within) == 12L, nrow(missing) == 4L,
              all(missing$region == "BLA" & missing$category == "Downregulated"), nrow(layers[[8]]) == nrow(missing))
    bars[, column := paste(c(Upregulated = "up", Downregulated = "down", "Non-DEG" = "nonDEG")[category],
                          ifelse(fos == "Fos_positive", "FosPos_CPM", "FosNeg_CPM"), sep = "_")]
    wide <- dcast(bars, region + scope ~ column, value.var = "mean_CPM")
    setcolorder(wide, c("region", "scope", "up_FosPos_CPM", "down_FosPos_CPM", "nonDEG_FosPos_CPM",
                        "up_FosNeg_CPM", "down_FosNeg_CPM", "nonDEG_FosNeg_CPM"))
    fwrite(wide[order(scope, region)], file.path(tables, "F02_six_column_means.tsv"), sep = "\t", na = "NA")
  }
  chart
}

pooled_folder <- file.path(figures, "pooled_DEGs")
dir.create(pooled_folder, showWarnings = FALSE)
save_chart(plot_fos_columns(pooled, pooled_stats, pooled_regional, split_deg = FALSE),
           file.path(pooled_folder, "F02_PR_pooled_DEG_accessibility"))
save_chart(plot_fos_columns(x, stats[category %in% classes], regional, split_deg = TRUE),
           file.path(figures, "F02_PR_direct_DEG_vs_nonDEG_accessibility"))
