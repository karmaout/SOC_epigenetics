# Draw the figure from the three small tables made by prepare_fam111a_promoter.R.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "reports/figures/Fam111a_promoter"
tracks <- fread(file.path(out, "animal_insertion_profiles.tsv"))
animals <- fread(file.path(out, "animal_peak_accessibility.tsv"))
tests <- fread(file.path(out, "peak_statistics.tsv"))
stopifnot(nrow(tracks) == 2400L, nrow(animals) == 72L, nrow(tests) == 12L)

sites <- c("TSS peak", "Downstream peak", "Distal intergenic")
for (d in list(tracks, animals)) {
  d[, pairing := factor(ifelse(condition %in% c("P_A", "P_R"), "Paired", "Unpaired"),
                        levels = c("Unpaired", "Paired"))]
  d[, phase := factor(ifelse(condition %in% c("P_A", "U_A"), "Acquisition", "Retrieval"),
                      levels = c("Acquisition", "Retrieval"))]
}
for (d in list(animals, tests)) d[, site := factor(site, levels = sites)]
for (d in list(tracks, animals, tests)) d[, region := factor(region, levels = c("BLA", "pPC"))]
tests[, phase := factor(ifelse(contrast == "acquisition", "Acquisition", "Retrieval"),
                        levels = levels(tracks$phase))]
tests[, significant := FDR < 0.05 & abs(log2FC) >= 0.5]
tests[, window := ifelse(site == "Distal intergenic", "Distal", "Promoter")]
for (d in list(tracks, tests)) {
  d[, view := factor(paste(region, tolower(window)),
                     levels = c("BLA promoter", "BLA distal", "pPC promoter", "pPC distal"))]
}
palette <- c(Unpaired = "#55738C", Paired = "#AF4935")
ink <- "#202F36"
paper <- theme_minimal(base_size = 10, base_family = "Arial") +
  theme(text = element_text(colour = ink),
        plot.title = element_text(size = 13, face = "bold", margin = margin(b = 4)),
        plot.subtitle = element_text(size = 9, colour = "#495759", margin = margin(b = 5)),
        axis.text = element_text(size = 8.5, colour = ink),
        axis.title = element_text(size = 9.5),
        axis.title.y = element_text(margin = margin(r = 7)),
        axis.line.x = element_line(colour = "#A1ABA9", linewidth = .3),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E3E8E7", linewidth = .27),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(size = 11, face = "bold", margin = margin(b = 4)),
        strip.text.y.left = element_text(size = 9, angle = 0, hjust = 1, face = "bold",
                                         margin = margin(r = 5)),
        panel.spacing.x = grid::unit(21, "pt"), panel.spacing.y = grid::unit(7, "pt"),
        plot.title.position = "plot", plot.margin = margin(3, 6, 3, 3))

# Repeat bin edges to draw the measured step profile without smoothing.
profile <- tracks[, .(density = mean(insertion_CPM)),
                  by = .(view, phase, pairing, bin, start_from_TSS)]
setorder(profile, view, phase, pairing, bin)
step <- profile[rep(seq_len(.N), each = 2L)]
step[, x := (start_from_TSS + rep(c(0L, 100L), length.out = .N)) / 1000]
bands <- tests[, .(view, site, phase, significant, xmin = (start_1based - TSS_1based) / 1000,
                   xmax = (end_1based - TSS_1based) / 1000)]
tss_lines <- bands[site == "TSS peak", .(view, phase, position = 0)]
track_top <- ceiling(max(profile$density) / 10) * 10
profiles_plot <- ggplot() +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = significant),
            colour = NA) +
  geom_segment(data = tss_lines, aes(x = position, xend = position), y = 0, yend = track_top,
               colour = "#66736D", linewidth = .35, linetype = "33") +
  geom_path(data = step, aes(x, density, colour = pairing, group = pairing), linewidth = .78) +
  geom_text(data = bands[phase == "Acquisition"], aes((xmin + xmax) / 2, track_top + 3,
            label = c("TSS", "Downstream", "Intergenic")[as.integer(site)]),
            colour = "#49544F", family = "Arial", size = 2.7, vjust = .5) +
  facet_grid(phase ~ view, switch = "y", scales = "free_x") +
  scale_colour_manual(NULL, values = palette, guide = guide_legend(order = 1)) +
  scale_fill_manual(NULL, values = c("TRUE" = "#F1D399", "FALSE" = "#E9EAE6"),
                    breaks = c(TRUE, FALSE), labels = c("Significant DAR", "Other called peak"),
                    guide = guide_legend(order = 2)) +
  scale_x_continuous(breaks = c(-2:3, 17:22), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, track_top, by = 10), limits = c(0, track_top + 6), expand = c(0, 0)) +
  labs(title = "A   ATAC insertion profiles",
       subtitle = "Each line shows the mean of three animals per condition. The promoter and distal windows each span 5 kb.",
       x = "Distance from the Fam111a transcription start site (kb)", y = "Insertion CPM per 100 bp") +
  paper +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.spacing.x = grid::unit(15, "pt"), panel.spacing.x = grid::unit(15, "pt"),
        legend.key.width = grid::unit(21, "pt"), legend.box.spacing = grid::unit(0, "pt"))

xpos <- c(U_A = 1, P_A = 2, U_R = 3.45, P_R = 4.45)
animals[, x := unname(xpos[condition])]
setorder(animals, region, site, condition, library_id)
animals[, plot_x := x + c(-.15, 0, .15), by = .(region, site, condition)]
means <- animals[, .(avg = mean(peak_CPM)), by = .(region, site, x)]
ends <- animals[, .(height = max(peak_CPM) + 10), by = .(region, site, phase)]
brackets <- merge(tests, ends, by = c("region", "site", "phase"))
brackets[, `:=`(a = unname(xpos[denominator]), b = unname(xpos[numerator]))]
brackets[, label := paste("FDR", ifelse(FDR < 1e-4, formatC(FDR, digits = 2, format = "e"),
                                  ifelse(FDR > 0.995, "> 0.99", formatC(FDR, digits = 3, format = "g"))))]
brackets[, label := gsub("e-0", "e-", gsub(" +", " ", label), fixed = TRUE)]
points_plot <- ggplot(animals) +
  geom_segment(data = means, aes(x = x - .29, xend = x + .29, y = avg, yend = avg),
               colour = ink, linewidth = .55) +
  geom_point(aes(plot_x, peak_CPM, fill = pairing), shape = 22, size = 2.55,
             stroke = .35, colour = "white", show.legend = FALSE) +
  geom_segment(data = brackets, aes(x = a, xend = b, y = height, yend = height),
               linewidth = .32, colour = "#919C99") +
  geom_segment(data = brackets, aes(x = a, xend = a, y = height, yend = height - 2.5),
               linewidth = .32, colour = "#919C99") +
  geom_segment(data = brackets, aes(x = b, xend = b, y = height, yend = height - 2.5),
               linewidth = .32, colour = "#919C99") +
  geom_text(data = brackets, aes(x = (a + b) / 2, y = height + 1.7, label = label, colour = significant,
                                fontface = ifelse(significant, "bold", "plain")),
            family = "Arial", vjust = 0, size = 2.75, show.legend = FALSE) +
  facet_grid(region ~ site, switch = "y",
             labeller = labeller(site = c("TSS peak" = "TSS promoter peak",
                                          "Downstream peak" = "Downstream promoter peak",
                                          "Distal intergenic" = "Distal intergenic peak"))) +
  scale_fill_manual(values = palette) +
  scale_colour_manual(values = c("TRUE" = "#814811", "FALSE" = "#536265")) +
  scale_x_continuous(breaks = xpos, labels = c("UA", "PA", "UR", "PR"),
                     limits = c(.48, 4.97), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 150, 30),
                     limits = c(0, max(brackets$height) + 16), expand = c(0, 0)) +
  labs(title = "B   Accessibility by animal at the Fam111a locus",
       subtitle = "Each square is one animal. Bars show group means. Brackets give the genome-wide FDR for each peak.",
       x = NULL, y = "Peak accessibility (CPM)",
       caption = "UA and PA = unpaired and paired acquisition.   UR and PR = unpaired and paired retrieval.") +
  paper + theme(plot.margin = margin(9, 20, 10, 16),
                plot.caption = element_text(size = 8.5, colour = "#465757", hjust = 0, margin = margin(t = 7)),
                plot.caption.position = "plot")

panel_a <- wrap_plots(profiles_plot) +
  plot_annotation(title = "Chromatin accessibility at the Fam111a locus",
                  subtitle = "VGLUT1 neurons  ·  Rat mRatBN7.2  ·  Transcription start site at chr1:209,640,953 (+ strand)",
                  theme = theme(plot.title = element_text(family = "Arial", size = 19, face = "bold", colour = ink),
                                plot.subtitle = element_text(family = "Arial", size = 10, colour = "#465757",
                                                             margin = margin(t = 3, b = 10)),
                                plot.margin = margin(13, 14, 6, 13)))
height_a <- 4.7
height_b <- 3.95
heights <- c(height_a, height_b)
width <- 11.2
stem <- file.path(out, "Fam111a_promoter_accessibility")
draw_figure <- function() {
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  # Measure text on the active export device so both formats use the displayed font.
  panels <- matrix(list(patchworkGrob(panel_a), ggplotGrob(points_plot)), ncol = 1)
  figure <- gtable::gtable_matrix("Fam111a", panels, widths = grid::unit(1, "null"),
                                  heights = grid::unit(heights, "null"))
  grid::grid.draw(figure)
}
if (capabilities("aqua")) {
  grDevices::quartz(type = "pdf", file = paste0(stem, ".pdf"), width = width, height = sum(heights), bg = "white")
} else {
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width, height = sum(heights), bg = "white")
}
draw_figure()
ragg::agg_png(paste0(stem, ".png"), width = width, height = sum(heights), units = "in", res = 300,
              background = "white")
draw_figure()
# Split at the fixed viewport boundary so the individual PNGs exactly reproduce the combined figure.
pixels <- png::readPNG(paste0(stem, ".png"))
cut <- round(height_a * 300)
stopifnot(dim(pixels)[1] == round(sum(heights) * 300), all(pixels[c(cut, cut + 1L), , ] == 1))
png::writePNG(pixels[seq_len(cut), , ], file.path(out, "Fam111a_panel_A_ATAC_insertion_profiles.png"), dpi = 300)
png::writePNG(pixels[(cut + 1L):dim(pixels)[1], , ], file.path(out, "Fam111a_panel_B_accessibility_by_animal.png"), dpi = 300)
