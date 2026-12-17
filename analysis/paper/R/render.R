# Run in Rscript. Use a new directory so existing figures stay intact.
entry <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(entry)), "00_theme_and_io.R"))
pdf(NULL)
source(file.path(SCRIPT_DIR, "panels_fig1.R"))
source(file.path(SCRIPT_DIR, "panels_fig2.R"))
source(file.path(SCRIPT_DIR, "panels_fig3.R"))
source(file.path(SCRIPT_DIR, "panels_fig4.R"))
source(file.path(SCRIPT_DIR, "panels_supp.R"))
source(file.path(SCRIPT_DIR, "extra_readouts.R"))
set.seed(20261217)

# --- Automated Integrity Assertions ------------------------------------------
run_assertions <- function() {
  f1  <- read_panel_tsv("F1c_g_summary.tsv")
  f2g <- read_panel_tsv("F2g_projection.tsv")
  f3a <- read_panel_tsv("F3a_plot.tsv")
  f3d <- read_panel_tsv("F3d_e_geometry.tsv")
  f4c <- read_panel_tsv("F4c_d_channels.tsv")
  f4d <- read_panel_tsv("F4d_diagnostic.tsv")

  stopifnot(abs(f1$relative_pct[f1$direction == "both" & f1$baseline == "zero"] - 29.953) < 0.01)
  stopifnot(max(abs(f2g$total_mse - (f2g$outside_mse + f2g$within_mse))) < 1e-12)
  stopifnot(abs(f3a$display_estimate[f3a$method == "LASSO" & f3a$contrast == "Combined"] - 84.4827586) < 1e-4)
  stopifnot(all(f3d$IL13_cosine > f3d$IL17A_cosine) && nrow(f3d) == 22L)
  stopifnot(identical(sort(f4c$channel), 1:9) && f4d$max_abs_case_difference[1] < 1e-14)
  cat("All 5 cross-figure numerical assertions PASSED.\n")
}

run_assertions()

# --- FIGURE 1 (178 x 150 mm, boxed 1a, square 1b tiles, aligned 1c/1d) -------
p1a <- build_1a()
p1b <- tag_panel(build_1b(), "b")
p1c <- tag_panel(build_1c(), "c")
p1axis <- tag_panel(axis_fixed(), "d")
p1d <- tag_panel(build_1d(), "e")
p1e <- tag_panel(build_1e(), "f")
p1f <- tag_panel(build_1f(), "g")
p1g <- tag_panel(build_1g(), "h")

f1_side <- (p1c / p1axis) + plot_layout(heights = c(1.32, 0.78))
f1_mid  <- (wrap_elements(full = p1b) | f1_side) + plot_layout(widths = c(1.62, 1.0))
f1_bot  <- (p1d | p1e | p1f | p1g) + plot_layout(widths = c(1.0, 0.96, 1.0, 1.18))
fig1 <- (p1a / f1_mid / wrap_elements(full = f1_bot)) +
  plot_layout(heights = c(41, 64, 44)) &
  theme(plot.background = element_rect(fill = PAL$white, colour = NA))
export_figure(fig1, "Figure1", 178, 150)

# --- FIGURE 2 (178 x 158 mm, 2a/2b/2c x-axes locked & 2d == 2e+2g+2h height) -
p2a  <- tag_panel(build_2a(), "a")
p2bc <- build_2bc()
p2d  <- tag_panel(build_2d(), "d")
p2e  <- tag_panel(build_2e(), "e")
p2f  <- tag_panel(build_2f(), "f")
p2g_parts <- build_2g()
p2g_l <- tag_panel(p2g_parts$left, "g")
p2g_z <- p2g_parts$zoom
p2h  <- tag_panel(loso_ranking(), "h")

f2_top   <- (p2a | p2bc$b | p2bc$c1 | p2bc$c2) + plot_layout(widths = c(1.12, 0.68, 0.60, 0.62))
f2_r_mid <- ((p2e / p2g_l) | (p2f / p2g_z)) + plot_layout(widths = c(1.30, 1.0))
f2_right <- (f2_r_mid / p2h) + plot_layout(heights = c(72, 34))
f2_bot   <- (p2d | f2_right) + plot_layout(widths = c(0.84, 1.46))
fig2 <- (f2_top / f2_bot) + plot_layout(heights = c(52, 106)) &
  theme(plot.background = element_rect(fill = PAL$white, colour = NA))
export_figure(fig2, "Figure2", 178, 158)

# --- FIGURE 3 (178 x 158 mm, ab/cd/efg x-axes locked & ac aligned) -----------
p3a <- build_3a()
p3a$p1 <- tag_panel(p3a$p1, "a")
p3b <- build_3b()
p3b$full <- tag_panel(p3b$full, "b")
p3c <- tag_panel(build_3c(), "c")
p3d <- tag_panel(build_3d(), "d")
p3e <- tag_panel(build_3e(), "e")
p3f <- tag_panel(build_3f(), "f")
p3g <- tag_panel(omission_by_arm(), "g")

f3_r1 <- (p3a$p1 | p3a$p2 | p3a$p3 | p3b$full | p3b$zoom) +
  plot_layout(widths = c(0.86, 0.72, 0.72, 1.08, 0.80))
f3_r2 <- (wrap_elements(full = p3c) | p3d) + plot_layout(widths = c(1.06, 1.0))
f3_r3 <- (p3e | p3f | p3g) + plot_layout(widths = c(1.32, 1.06, 0.90))
fig3 <- (wrap_elements(full = f3_r1) / f3_r2 / wrap_elements(full = f3_r3)) + plot_layout(heights = c(56, 56, 46)) &
  theme(plot.background = element_rect(fill = PAL$white, colour = NA))
export_figure(fig3, "Figure3", 178, 158)

# --- FIGURE 4 (178 x 148 mm, clean single d tag & compact aligned rows) ------
p4a <- tag_panel(build_4a(), "a")
p4b <- tag_panel(build_4b(), "b")
p4c <- tag_panel(build_4c(), "c")
p4d <- tag_panel(build_4d(), "d")
p4e <- tag_panel(build_4e(), "e")
p4f <- tag_panel(build_4f(), "f")
p4g <- tag_panel(build_4g(), "g")

f4_r1 <- (p4a | p4b | state_folds()) + plot_layout(widths = c(1.60, 1.24, 0.66))
f4_r2 <- (wrap_elements(full = p4c) | wrap_elements(full = p4d) | p4e) +
  plot_layout(widths = c(0.84, 2.26, 0.92))
f4_r3 <- (p4f | p4g) + plot_layout(widths = c(1.0, 1.08))
fig4 <- (wrap_elements(full = f4_r1) / f4_r2 / wrap_elements(full = f4_r3)) +
  plot_layout(heights = c(48, 54, 46)) &
  theme(plot.background = element_rect(fill = PAL$white, colour = NA))
export_figure(fig4, "Figure4", 178, 148)

# --- SUPPLEMENTARY FIGURES S1-S5 (compact row gaps) --------------------------
export_figure(build_figS1(), "FigureS1", 178, 64)
export_figure(build_figS2(), "FigureS2", 178, 162)
export_figure(build_figS3(), "FigureS3", 178, 150)
export_figure(build_figS4(), "FigureS4", 178, 166)
export_figure(build_figS5(), "FigureS5", 178, 64)


invisible(dev.off())
