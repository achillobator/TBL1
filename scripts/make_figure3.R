# ==============================================================================
# Figure 3 -- Cross-species repression assays (S. cerevisiae, N. benthamiana, HEK293)
# Self-contained, portable R script using only the trimmed CSV files in data/
# Run from the repository root:  Rscript scripts/make_figure3.R
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# ---- Configuration -----------------------------------------------------------
DATA_DIR <- "data"
OUT_DIR  <- "output"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

VARIANT_LEVELS <- c("TBL1XN", "R65Q", "R65W")
VARIANT_COLORS <- c(
  TBL1XN = "#0072B2", # Okabe-Ito blue
  R65Q   = "#56B4E9", # Okabe-Ito sky blue
  R65W   = "#E69F00"  # Okabe-Ito orange
)

HEK_LEVELS <- c("WT", "GFP", "dCas9", "TBL1XN", "R65Q", "R65W")
HEK_COLORS <- c(
  WT     = "#D9D9D9",
  GFP    = "#3B4252",
  dCas9  = "#64748B",
  TBL1XN = "#0072B2",
  R65Q   = "#56B4E9",
  R65W   = "#E69F00"
)

theme_pub <- function(base_size = 9, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.text         = element_text(colour = "black", size = base_size - 0.5),
      axis.title.y      = element_text(colour = "black", size = base_size, margin = margin(r = 5)),
      axis.line         = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks.length = unit(2.5, "pt"),
      panel.background  = element_rect(fill = "transparent", colour = NA),
      plot.background   = element_rect(fill = "transparent", colour = NA),
      plot.margin       = margin(6, 6, 4, 4)
    )
}

save_fig <- function(plot, stem, width, height) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), plot,
         width = width, height = height, device = cairo_pdf, bg = "transparent")
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = 600, bg = "transparent")
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggsave(file.path(OUT_DIR, paste0(stem, ".svg")), plot,
           width = width, height = height, device = svglite::svglite, bg = "transparent")
  }
}

# ---- Panel A: S. cerevisiae synthetic reporter -------------------------------
yeast <- read_csv(file.path(DATA_DIR, "fig3a_yeast_venus.csv"), show_col_types = FALSE) |>
  mutate(variant = factor(variant, levels = VARIANT_LEVELS))

ref_gm <- yeast |>
  filter(variant == "TBL1XN") |>
  summarise(g = exp(mean(log(venus)))) |>
  pull(g)

yeast_pts <- yeast |> mutate(pct = 100 * (venus / ref_gm - 1))
yeast_ctr <- yeast_pts |>
  group_by(variant) |>
  summarise(
    log_m  = mean(log(venus)),
    log_se = sd(log(venus)) / sqrt(n()),
    pct    = 100 * (exp(log_m) / ref_gm - 1),
    ymin   = 100 * (exp(log_m - log_se) / ref_gm - 1),
    ymax   = 100 * (exp(log_m + log_se) / ref_gm - 1),
    .groups = "drop"
  )

p_a <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = yeast_pts, aes(variant, pct, fill = variant),
             position = position_jitter(width = 0.08, height = 0, seed = 1),
             shape = 21, size = 1.6, stroke = 0.35, alpha = 0.65, colour = "black") +
  geom_errorbar(data = yeast_ctr, aes(variant, ymin = ymin, ymax = ymax),
                width = 0.14, linewidth = 0.55, colour = "black") +
  geom_point(data = yeast_ctr, aes(variant, pct, fill = variant),
             shape = 23, size = 4.2, stroke = 0.65, colour = "black") +
  scale_fill_manual(values = VARIANT_COLORS, guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.10))) +
  labs(x = NULL, y = "Change in Venus vs. TBL1XN (%)") +
  theme_pub()

# ---- Panel B: N. benthamiana transient reporter ------------------------------
tob <- read_csv(file.path(DATA_DIR, "fig3b_tobacco_venus.csv"), show_col_types = FALSE) |>
  mutate(variant = factor(variant, levels = VARIANT_LEVELS))

tob_ctr <- tob |>
  group_by(variant) |>
  summarise(
    m    = mean(pct_change),
    se   = sd(pct_change) / sqrt(n()),
    ymin = m - se,
    ymax = m + se,
    .groups = "drop"
  )

p_b <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = tob, aes(variant, pct_change, fill = variant),
             position = position_jitter(width = 0.08, height = 0, seed = 7),
             shape = 21, size = 1.6, stroke = 0.35, alpha = 0.65, colour = "black") +
  geom_errorbar(data = tob_ctr, aes(variant, ymin = ymin, ymax = ymax),
                width = 0.14, linewidth = 0.55, colour = "black") +
  geom_point(data = tob_ctr, aes(variant, m, fill = variant),
             shape = 23, size = 4.2, stroke = 0.65, colour = "black") +
  scale_fill_manual(values = VARIANT_COLORS, guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_y_continuous(breaks = pretty_breaks(n = 5), expand = expansion(mult = c(0.10, 0.10))) +
  labs(x = NULL, y = "Change in Venus,\nguide E vs. guide A (%)") +
  theme_pub()

# ---- Panel C: HEK293 dCas9 reporter ------------------------------------------
hek <- read_csv(file.path(DATA_DIR, "fig3c_hek293_gfp.csv"), show_col_types = FALSE) |>
  mutate(line = factor(line, levels = HEK_LEVELS))

p_c_main <- ggplot(hek, aes(line, rel_to_GFP, fill = line)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey75", linewidth = 0.4) +
  geom_point(shape = 23, size = 4.2, colour = "black", stroke = 0.65) +
  scale_fill_manual(values = HEK_COLORS, guide = "none") +
  scale_y_continuous(limits = c(-0.05, 1.15), breaks = seq(0, 1.0, by = 0.25),
                     labels = number_format(accuracy = 0.01), expand = expansion(mult = c(0.02, 0.02))) +
  labs(y = "Normalized GFP (AU)") +
  theme_pub() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), plot.margin = margin(6, 6, 2, 6))

annot_long <- tibble(
  line      = HEK_LEVELS,
  GFP       = c("-", "+", "+", "+", "+", "+"),
  sgRNA     = c("-", "-", "+", "+", "+", "+"),
  Repressor = c("-", "-", "none", "TBL1XN", "R65Q", "R65W")
) |>
  pivot_longer(-line, names_to = "row", values_to = "val") |>
  mutate(
    line     = factor(line, levels = HEK_LEVELS),
    row      = factor(row, levels = rev(c("GFP", "sgRNA", "Repressor"))),
    row_idx  = as.numeric(row),
    fontface = ifelse(row == "Repressor" & !val %in% c("-", "none"), "bold", "plain")
  )

p_c_table <- ggplot(annot_long, aes(line, row)) +
  geom_tile(aes(fill = factor(row_idx %% 2)), colour = NA, height = 0.92) +
  scale_fill_manual(values = c("0" = "#F4F5F7", "1" = "transparent"), guide = "none") +
  geom_text(aes(label = val, fontface = fontface), family = "Helvetica", size = 2.6, colour = "black") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9, base_family = "Helvetica") +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(face = "italic", colour = "black", hjust = 1, size = 8.5),
        axis.ticks = element_blank(), panel.grid = element_blank(),
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        plot.margin = margin(0, 6, 4, 6))

p_c <- (p_c_main / p_c_table + plot_layout(heights = c(3.2, 1.1))) &
  theme(plot.background = element_rect(fill = "transparent", colour = NA))

# ---- Export individual & combined panels -------------------------------------
save_fig(p_a, "fig3a_yeast",   width = 2.35, height = 2.4)
save_fig(p_b, "fig3b_tobacco", width = 2.35, height = 2.4)
save_fig(p_c, "fig3c_hek293",  width = 3.20, height = 2.6)

fig3_all <- (p_a | p_b | p_c) + plot_layout(widths = c(1, 1, 1.35))
save_fig(fig3_all, "fig3_combined", width = 7.8, height = 2.7)
