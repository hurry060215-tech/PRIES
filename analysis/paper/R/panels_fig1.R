# ==============================================================================
# panels_fig1.R
#   1c, 1d, 1f: SCOP translucent violins + jittered donor dots + white medians
# ==============================================================================

# --- Panel 1a: Exact v6 Vector Workflow Wrapped Cleanly as a Grob ------------
build_1a <- function() {
  wf_env <- new.env(parent = globalenv())
  wf_env$H <- 43
  wf_env$mm <- function(x) unit(x, "mm")
  wf_env$gp <- function(...) gpar(fontfamily = "Arial", ...)
  wf_env$ink <- PAL$ink
  wf_env$mid <- PAL$mid
  wf_env$rule_c <- PAL$rule
  wf_env$white <- PAL$white
  wf_env$g_dk <- PAL$indep_dk
  wf_env$g_md <- PAL$indep
  wf_env$g_lt <- PAL$zero
  wf_env$c_picn <- PAL$pries
  wf_env$c_picn_d <- PAL$pries_dk
  wf_env$c_sage <- PAL$nnls
  wf_env$c_clay <- PAL$indep_nn
  wf_env$c_clay_d <- PAL$indep_nn_dk
  wf_env$f1_coral <- PAL$indep_nn
  wf_env$f2_mint <- PAL$nnls
  wf_env$pal_f1_div <- PAL_DIV

  wf_env$tx <- function(x, y, t, sz = 7.0, col = wf_env$ink, b = FALSE, ha = "left", va = "centre") {
    grid.text(t, wf_env$mm(x), wf_env$mm(wf_env$H - y), just = c(ha, va),
              gp = wf_env$gp(col = col, fontsize = sz, fontface = if (b) "bold" else "plain"))
  }
  wf_env$ln <- function(x, y, xx, yy, c = wf_env$ink, l = 0.45, d = 1) {
    grid.lines(wf_env$mm(c(x, xx)), wf_env$mm(wf_env$H - c(y, yy)),
               gp = wf_env$gp(col = c, lwd = l, lty = d, lineend = "round"))
  }
  wf_env$arr <- function(x, y, xx, yy, c = wf_env$ink, l = 0.62) {
    grid.lines(wf_env$mm(c(x, xx)), wf_env$mm(wf_env$H - c(y, yy)),
               arrow = arrow(type = "closed", length = wf_env$mm(1.0)),
               gp = wf_env$gp(col = c, fill = c, lwd = l))
  }
  wf_env$rect_g <- function(x, y, w, h, fill = NA, stroke = NA, l = 0.42) {
    grid.rect(wf_env$mm(x + w / 2), wf_env$mm(wf_env$H - y - h / 2), wf_env$mm(w), wf_env$mm(h),
              gp = wf_env$gp(fill = fill, col = stroke, lwd = l))
  }
  wf_env$rrect_g <- function(x, y, w, h, r = 1.2, fill = NA, stroke = NA, l = 0.42) {
    grid.roundrect(wf_env$mm(x + w / 2), wf_env$mm(wf_env$H - y - h / 2), wf_env$mm(w), wf_env$mm(h),
                   r = wf_env$mm(r), gp = wf_env$gp(fill = fill, col = stroke, lwd = l))
  }
  wf_env$oval <- function(x, y, w, h, fill = NA, stroke = wf_env$ink, l = 0.42) {
    t <- seq(0, 2 * pi, length.out = 65)
    grid.polygon(wf_env$mm(x + cos(t) * w / 2), wf_env$mm(wf_env$H - y + sin(t) * h / 2),
                 gp = wf_env$gp(fill = fill, col = stroke, lwd = l))
  }
  wf_env$polyline <- function(x, y, col, lwd = 1) {
    grid.lines(wf_env$mm(x), wf_env$mm(wf_env$H - y),
               gp = wf_env$gp(col = col, lwd = lwd, linejoin = "round", lineend = "round"))
  }
  wf_env$hline <- function(y) wf_env$ln(1, y, 177, y, wf_env$rule_c, 0.48)
  wf_env$gaussian <- function(x, y, w, h, fill, col) {
    a <- seq(0, 2 * pi, length.out = 90)
    v <- 1 + 0.14 * cos(3 * a + 0.4) + 0.08 * cos(5 * a)
    grid.polygon(wf_env$mm(x + v * w * cos(a) / 2), wf_env$mm(wf_env$H - y + v * h * sin(a) / 2),
                 gp = wf_env$gp(fill = fill, col = col, lwd = 0.65))
  }
  wf_env$dish <- function(x, y, w = 16.5, stim = FALSE) {
    sc <- w / 21
    fill_b <- if (stim) "#FCEBE6" else "#E6F2F9"
    fill_m <- if (stim) "#F8DCD5" else "#D3E8F5"
    wf_env$oval(x, y + 2.4 * sc, w, 6.8 * sc, fill_b, wf_env$ink, 0.65)
    wf_env$rect_g(x - w / 2, y, w, 2.4 * sc, fill_b)
    for (i in c(-1, 1)) wf_env$ln(x + i * w / 2, y, x + i * w / 2, y + 2.4 * sc, wf_env$ink, 0.65)
    wf_env$oval(x, y, w, 6.8 * sc, "#FAFCFE", wf_env$ink, 0.65)
    wf_env$oval(x, y + 0.7 * sc, w - 0.55 * sc, 4.8 * sc, fill_m, NA)
    for (j in 1:3) {
      u <- x + c(-4.2, 3.0, 0)[j] * sc
      v <- y + c(0, -0.35, 1.5)[j] * sc
      wf_env$gaussian(u, v, 4.2 * sc, 1.6 * sc, "#8CD3EA", wf_env$c_picn_d)
    }
    if (stim) {
      for (k in 1:3) wf_env$oval(x + c(-5.6, 4.8, -0.8)[k] * sc, y + c(1.4, 1.2, -1.4)[k] * sc,
                                 1.85 * sc, 1.85 * sc, wf_env$f1_coral, wf_env$c_clay_d, 0.45)
    }
  }
  wf_env$strip <- function(x, y, values, w = 16, h = 2.6, p = wf_env$pal_f1_div) {
    n <- length(values)
    for (j in seq_along(values)) wf_env$rect_g(x + (j - 1) * w / n, y, w / n, h, p[values[j]], wf_env$white, 0.25)
  }
  wf_env$receptor_y <- function(x, y, s = 1, col = wf_env$c_picn_d, cross = FALSE) {
    for (i in c(-1, 1)) {
      wf_env$ln(x, y, x + i * 1.55 * s, y - 1.85 * s, col, 1.45)
      wf_env$ln(x + i * 1.55 * s, y - 1.85 * s, x + i * 1.55 * s, y - 2.65 * s, col, 1.45)
    }
    wf_env$ln(x, y, x, y + 2.3 * s, col, 1.45)
    if (cross) {
      wf_env$ln(x - 2.4 * s, y + 2.1 * s, x + 2.4 * s, y - 2.2 * s, wf_env$f1_coral, 1.65)
      wf_env$ln(x - 2.4 * s, y - 2.2 * s, x + 2.4 * s, y + 2.1 * s, wf_env$f1_coral, 1.65)
    }
  }
  wf_env$draw_empty_set <- function(x, y, r = 1.15, col = wf_env$mid) {
    wf_env$oval(x, y, 2 * r, 2 * r, NA, col, 0.72)
    wf_env$ln(x - r * 1.15, y + r * 1.15, x + r * 1.15, y - r * 1.15, col, 0.72)
  }
  wf_env$rankbar <- function(x, y, w = 15, h = 3) {
    for (i in 1:3) wf_env$rect_g(x, y + (i - 1) * h, w * c(0.9, 0.56, 0.32)[i], h * 0.57,
                                 c(wf_env$c_picn, wf_env$f2_mint, wf_env$g_md)[i])
  }

  sys.source(file.path(ART_DIR, "workflow.R"), envir = wf_env)
  g <- grid.grabExpr(wf_env$workflow(), width = 178 / 25.4, height = 43 / 25.4,
    device = function(width,height,...) cairo_pdf(file.path(RENDER_TMP,"workflow_capture.pdf"),width=width,height=height,family="Arial"))
  wrap_elements(full = g)
}

# --- Panel 1b: High-Density Diverging Pastel Expression Heatmap (23 Genes) ---
build_1b <- function() {
  df <- read_panel_tsv("F1b_23genes.tsv", c("direction", "gene", "gene_order", "unit", "value"))
  genes <- df$gene[df$direction == "omit_IL13" & df$unit == "Reference"]
  genes <- genes[order(df$gene_order[df$direction == "omit_IL13" & df$unit == "Reference"])]

  units_ord <- c("Reference", sprintf("D%02d", 1:22))
  df$gene_f <- factor(df$gene, levels = rev(genes))
  # Insert a 0.6-column gap between Reference (x=1) and 22 donors (x=2.6..23.6)
  df$x <- ifelse(df$unit == "Reference", 1.0, match(df$unit, units_ord) + 0.55)
  df$val_c <- pmax(pmin(df$value, 1.5), -1.5)

  make_hm <- function(dir_key, title_str, show_y = FALSE, show_leg = FALSE) {
    sub <- df[df$direction == dir_key, , drop = FALSE]
    t_col <- if (dir_key == "omit_IL13") PAL$il13_dk else PAL$il17_dk
    ggplot(sub, aes(x = x, y = gene_f, fill = val_c)) +
      geom_tile(width = 0.94, height = 0.88, colour = PAL$white, linewidth = 0.18) +
      scale_fill_gradientn(
        guide = guide_colourbar(display="rectangles", nbin=300),
        colours = PAL_DIV, limits = c(-1.5, 1.5),
        breaks = c(-1.5, 0, 1.5), labels = c("\u22121.5", "0", "+1.5"),
        name = expression(Delta*log[2]*FC)
      ) +
      scale_x_continuous(limits = c(0.4, 24.1), breaks = c(1.0, 13.0),
                         labels = c("Ref", paste0(title_str,"  (n = 22)")), expand = c(0, 0)) +
      labs(title = NULL, x = NULL, y = NULL) +
      theme_pries() +
      theme(
        plot.title   = element_text(size = 7.4, face = "bold", hjust = 0.5, colour = t_col, margin = margin(b = 1.5)),
        axis.line    = element_blank(),
        axis.ticks   = element_blank(),
        axis.text.x  = element_text(size = 6.3, colour = PAL$ink, margin = margin(t = 0.8)),
        axis.text.y  = if (show_y) element_text(size = 6.4, colour = PAL$ink, face = "italic") else element_blank(),
        legend.position = if (show_leg) "right" else "none",
        legend.title    = element_text(size = 6.2, face = "bold", colour = PAL$ink),
        legend.text     = element_text(size = 5.9, colour = PAL$ink),
        legend.key.width  = unit(2.2, "mm"),
        legend.key.height = unit(9.5, "mm"),
        plot.margin  = margin(1.5, if (show_leg) 1.5 else 1.2, 1.5, if (show_y) 3.5 else 0.5, unit = "mm")
      )
  }

  p_l <- make_hm("omit_IL13", "Omit IL-13", show_y = TRUE,  show_leg = FALSE)
  p_r <- make_hm("omit_IL17A", "Omit IL-17A", show_y = FALSE, show_leg = TRUE)
  (p_l | p_r) + plot_layout(widths = c(1, 1))
}

# --- Panel 1c: Reference Specificity (SCOP Violins + Raw Dots + White Mean) --
build_1c <- function() {
  pts <- read_panel_tsv("F1c_paired.tsv", c("display_id", "direction", "comparator", "difference"))
  sm  <- read_panel_tsv("F1c_g_summary.tsv", c("direction", "baseline", "delta", "lo", "hi"))

  pts <- pts[pts$direction == "both", , drop = FALSE]
  sm  <- sm[sm$direction == "both", , drop = FALSE]

  ord <- c("zero", "swapped", "shuffled")
  lbl <- c("zero" = "vs Zero", "swapped" = "vs Swapped", "shuffled" = "vs Shuffled")
  v_fill <- c("zero" = PAL$pries_lt, "swapped" = PAL$il17_lt, "shuffled" = PAL$loss_lt)
  p_col  <- c("zero" = PAL$pries,    "swapped" = PAL$il17,    "shuffled" = PAL$loss)

  pts$comp_f <- factor(pts$comparator, levels = ord)
  pts$x_pt   <- as.numeric(pts$comp_f) + ave(pts$difference, pts$comp_f, FUN = function(v) det_offset(v, 0.14))
  sm$x       <- match(sm$baseline, ord)

  ggplot() +
    geom_hline(yintercept = 0, colour = PAL$muted, linewidth = 0.32, linetype = "dashed") +
    geom_violin(data = pts, aes(x = comp_f, y = difference, fill = comp_f),
                colour = NA, width = 0.72, alpha = 0.85, trim = TRUE) +
    geom_point(data = pts, aes(x = x_pt, y = difference, colour = comp_f),
               shape = 16, size = 1.55, alpha = 0.85) +
    geom_segment(data = sm, aes(x = x, xend = x, y = lo, yend = hi),
                 colour = PAL$ink, linewidth = 0.75, lineend = "round") +
    geom_point(data = sm, aes(x = x, y = delta),
               shape = 23, fill = PAL$white, colour = PAL$ink, size = 2.4, stroke = 0.65) +
    geom_text(data = sm, aes(x = x, y = 0.0048, label = fmt_minus(sprintf("%.4f", delta))),
              size = 2.05, fontface = "bold", colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = v_fill) +
    scale_colour_manual(values = p_col) +
    scale_x_discrete(labels = unname(lbl[ord])) +
    scale_y_continuous(limits = c(-0.038, 0.008), breaks = c(-0.04, -0.02, 0),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 2))) +
    labs(title = NULL, x = NULL, y = "\u0394MSE vs control \u2193") +
    theme_pries() +
    theme(plot.margin = margin(1.5, 2.2, 1.5, 1.8, unit = "mm"))
}

# --- Panel 1d: Per-Donor Agreement (SCOP Violins + Raw Dots + Medians) -------
build_1d <- function() {
  df <- read_panel_tsv("F1d_f_donor_metrics.tsv", c("arm", "model", "pearson_r", "spearman_rho"))
  df <- df[df$model == "Matched", , drop = FALSE]
  df$sig <- ifelse(grepl("13", df$arm), "IL-13", "IL-17A")

  long <- rbind(
    data.frame(sig = df$sig, met = "Pearson r",    val = df$pearson_r),
    data.frame(sig = df$sig, met = "Spearman rho", val = df$spearman_rho)
  )
  long$grp <- paste(long$sig, long$met, sep = "_")
  g_ord <- c("IL-13_Pearson r", "IL-13_Spearman rho", "IL-17A_Pearson r", "IL-17A_Spearman rho")
  x_pos <- c(1.0, 1.58, 2.50, 3.08)
  long$x0 <- x_pos[match(long$grp, g_ord)]
  long$x  <- long$x0 + ave(long$val, long$grp, FUN = function(v) det_offset(v, 0.09))

  meds <- aggregate(val ~ grp + met + x0, long, median)

  ggplot(long, aes(x = x0, y = val, group = grp, fill = met)) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_violin(colour = NA, width = 0.44, alpha = 0.80, trim = TRUE) +
    geom_point(aes(x = x, colour = met), shape = 16, size = 1.35, alpha = 0.82) +
    geom_point(data = meds, aes(x = x0, y = val), shape = 21, fill = PAL$white,
               colour = PAL$ink, size = 2.0, stroke = 0.58, inherit.aes = FALSE) +
    geom_text(data = meds, aes(x = x0, y = 0.94, label = sprintf("%.2f", val)),
              size = 1.95, fontface = "bold", colour = PAL$ink, family = "Arial", inherit.aes = FALSE) +
    scale_fill_manual(values = c("Pearson r" = PAL$pries_lt, "Spearman rho" = PAL$indep_nn_lt)) +
    scale_colour_manual(values = c("Pearson r" = PAL$pries, "Spearman rho" = PAL$indep_nn)) +
    scale_x_continuous(limits = c(0.60, 3.48), breaks = c(1.29, 2.79), labels = c("IL-13", "IL-17A")) +
    scale_y_continuous(limits = c(-0.08, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
    labs(title = NULL, x = NULL, y = "Correlation \u2191") +
    theme_pries() +
    theme(
      legend.position   = "bottom",
      legend.text       = element_text(size = 5.9),
      legend.key.size   = unit(2.2, "mm"),
      legend.margin     = margin(t = -4.2, b = -1.5),
      legend.box.margin = margin(t = -2.0),
      plot.margin       = margin(1.0, 1.4, 0.8, 1.6, unit = "mm")
    )
}

# --- Panel 1e: Donor-Mean Predicted vs Observed Scatter ----------------------
build_1e <- function() {
  df <- read_panel_tsv("F1e_gene_scatter.tsv", c("arm", "observed", "predicted", "r"))
  df$sig <- ifelse(grepl("13", df$arm), "IL-13", "IL-17A")
  pts <- df

  r13 <- df$r[df$sig == "IL-13"][1]
  r17 <- df$r[df$sig == "IL-17A"][1]

  ggplot(pts, aes(x = predicted, y = observed, colour = sig)) +
    geom_abline(slope = 1, intercept = 0, colour = PAL$muted, linewidth = 0.35, linetype = "dashed") +
    geom_point(shape = 16, size = 0.58, alpha = 0.23) +
    annotate("text", x = -1.82, y = 1.92, label = sprintf("IL-13: r = %.2f", r13),
             hjust = 0, size = 2.0, fontface = "bold", colour = PAL$il13_dk, family = "Arial") +
    annotate("text", x = -1.82, y = 1.49, label = sprintf("IL-17A: r = %.2f", r17),
             hjust = 0, size = 2.0, fontface = "bold", colour = PAL$il17_dk, family = "Arial") +
    scale_colour_manual(values = c("IL-13" = PAL$il13, "IL-17A" = PAL$il17)) +
    scale_x_continuous(limits = c(-2.04, 2.08), breaks = c(-2, 0, 2), labels = function(v) fmt_minus(as.character(v))) +
    scale_y_continuous(limits = c(-2.04, 2.08), breaks = c(-2, 0, 2), labels = function(v) fmt_minus(as.character(v))) +
    labs(title = NULL, x = expression("Predicted "*Delta*log[2]), y = expression("Observed "*Delta*log[2])) +
    theme_pries() +
    theme(plot.margin = margin(1.5, 1.5, 1.5, 1.4, unit = "mm"))
}

# --- Panel 1f: Sign Agreement (SCOP Violins + Raw Dots + White Medians) ------
build_1f <- function() {
  df <- read_panel_tsv("F1d_f_donor_metrics.tsv", c("arm", "model", "sign_top20"))
  df$sig <- ifelse(grepl("13", df$arm), "IL-13", "IL-17A")
  df$pct <- df$sign_top20 * 100
  df$grp <- paste(df$sig, df$model, sep = "_")

  g_ord <- c("IL-13_Matched", "IL-13_Wrong ligand", "IL-17A_Matched", "IL-17A_Wrong ligand")
  x_pos <- c(1.0, 1.58, 2.50, 3.08)
  df$x0 <- x_pos[match(df$grp, g_ord)]
  df$x  <- df$x0 + ave(df$pct, df$grp, FUN = function(v) det_offset(v, 0.09))
  meds  <- aggregate(pct ~ grp + model + x0, df, mean)

  ggplot(df, aes(x = x0, y = pct, group = grp, fill = model)) +
    geom_hline(yintercept = 50, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_violin(colour = NA, width = 0.44, alpha = 0.80, trim = TRUE) +
    geom_point(aes(x = x, colour = model), shape = 16, size = 1.35, alpha = 0.82) +
    geom_point(data = meds, aes(x = x0, y = pct), shape = 21, fill = PAL$white,
               colour = PAL$ink, size = 2.0, stroke = 0.58, inherit.aes = FALSE) +
    geom_text(data = meds, aes(x = x0, y = 99, label = sprintf("%.1f", pct)),
              size = 1.9, fontface = "bold", colour = PAL$ink, family = "Arial", inherit.aes = FALSE) +
    scale_fill_manual(values = c("Matched" = PAL$pries_lt, "Wrong ligand" = PAL$indep_lt)) +
    scale_colour_manual(values = c("Matched" = PAL$pries, "Wrong ligand" = PAL$indep)) +
    scale_x_continuous(limits = c(0.60, 3.48), breaks = c(1.29, 2.79), labels = c("IL-13", "IL-17A")) +
    scale_y_continuous(limits = c(38, 105), breaks = c(50, 75, 100)) +
    labs(title = NULL, x = NULL, y = "Sign match (%)") +
    theme_pries() +
    theme(
      legend.position   = "bottom",
      legend.text       = element_text(size = 5.9),
      legend.key.size   = unit(2.2, "mm"),
      legend.margin     = margin(t = -4.2, b = -1.5),
      legend.box.margin = margin(t = -2.0),
      plot.margin       = margin(1.0, 1.4, 0.8, 1.4, unit = "mm")
    )
}

# --- Panel 1g: Directional MSE Reduction (Luminous Horizontal Bars + CIs) ----
build_1g <- function() {
  df <- read_panel_tsv(
    "F1c_g_summary.tsv",
    c("direction", "baseline", "donors", "wins", "relative_pct", "pct_lo", "pct_hi")
  )
  df <- df[df$baseline == "zero", , drop = FALSE]
  ord  <- c("omit_IL13", "omit_IL17A", "both")
  lbl  <- c("omit_IL13" = "Omit IL-13", "omit_IL17A" = "Omit IL-17A", "both" = "Both (mean)")
  cols <- c("omit_IL13" = PAL$il13, "omit_IL17A" = PAL$il17, "both" = PAL$pries)

  df <- df[match(ord, df$direction), , drop = FALSE]
  df$y <- 3:1
  df$win_lbl <- sprintf("%.2f%% (%d/%d)", df$relative_pct, df$wins, df$donors)

  ggplot(df, aes(y = y)) +
    geom_rect(aes(xmin = 0, xmax = relative_pct, ymin = y - 0.28, ymax = y + 0.28, fill = direction), colour = NA) +
    geom_segment(aes(x = pct_lo, xend = pct_hi, y = y, yend = y), colour = PAL$ink, linewidth = 0.55, lineend = "round") +
    geom_text(aes(x = pct_hi + 1.4, y = y, label = win_lbl),
              hjust = 0, size = 1.95, fontface = "bold", colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = cols) +
    scale_x_continuous(limits = c(0, 74), breaks = c(0, 20, 40, 60), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, 3.6), breaks = 3:1, labels = unname(lbl[ord]), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = NULL, x = "MSE reduction (%) \u2191", y = NULL) +
    theme_pries() +
    theme(plot.margin = margin(1.5, 4.5, 1.5, 1.4, unit = "mm"))
}
