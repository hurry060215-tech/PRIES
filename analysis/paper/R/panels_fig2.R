# ==============================================================================
# panels_fig2.R
# and reference-space error decomposition. Borderless bars & solid shapes.
# ==============================================================================

# --- Panel 2a: Held-Out Response Prediction MSE (7 Methods, Borderless Bars) -
build_2a <- function() {
  df <- read_panel_tsv(
    "F2a_c_methods.tsv",
    c("method", "display_name", "mean_mse", "mse_lo", "mse_hi")
  )
  df <- df[is.finite(df$mean_mse), , drop = FALSE]

  ord <- c("PRIES", "Joint OLS", "NNLS+L2", "LASSO", "Elastic Net", "Independent", "Zero change")
  df <- df[match(ord, df$display_name), , drop = FALSE]
  df$display_name <- factor(df$display_name, levels = rev(ord))
  df$y <- as.numeric(df$display_name)
  df$bar_border <- ifelse(df$display_name == "Zero change", "#A5B5C1", NA)

  pries_mse <- df$mean_mse[df$display_name == "PRIES"]
  indep_mse <- df$mean_mse[df$display_name == "Independent"]
  rel_drop  <- (1 - pries_mse / indep_mse) * 100

  ggplot(df, aes(y = y)) +
    geom_rect(aes(xmin = 0, xmax = mean_mse, ymin = y - 0.31, ymax = y + 0.31, fill = display_name),
              colour = df$bar_border, linewidth = 0.25) +
    geom_segment(aes(x = mse_lo, xend = mse_hi, y = y, yend = y),
                 colour = PAL$ink, linewidth = 0.45, lineend = "round") +
    geom_text(
      aes(x = mse_hi + 0.009, y = y, label = sprintf("%.4f", mean_mse),
          fontface = ifelse(display_name == "PRIES", "bold", "plain")),
      hjust = 0, size = 2.1, colour = PAL$ink, family = "Arial"
    ) +
    # Clean open top-right whitespace (right of PRIES / Joint OLS)
    annotate("text", x = 0.443, y = 6.55,
             label = fmt_minus(sprintf("-%.1f%% vs indep.", rel_drop)),
             hjust = 1, vjust = 0.5, size = 1.9, fontface = "bold",
             colour = PAL$pries_dk, family = "Arial") +
    scale_fill_manual(values = method_bar_fill) +
    scale_x_continuous(limits = c(0, 0.455), breaks = c(0, 0.1, 0.2, 0.3, 0.4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 7.55), breaks = 1:7, labels = levels(df$display_name),
                       expand = c(0, 0)) +
    labs(title = NULL, x = "Held-out MSE \u2193", y = NULL) +
    theme_pries() +
    theme(plot.margin = margin(1.2, 2.0, 1.2, 1.8, unit = "mm"))
}

# --- Panels 2b & 2c: Shared-Axis Paired Top-1 Diff + Top-1 & MRR (11 Methods)-
build_2bc <- function() {
  m_df <- read_panel_tsv(
    "F2a_c_methods.tsv",
    c("method", "display_name", "top1", "top1_lo", "top1_hi", "mrr", "mrr_lo", "mrr_hi")
  )
  p_df <- read_panel_tsv(
    "F2b_paired.tsv",
    c("comparator", "metric", "mean", "lo", "hi")
  )

  # Fixed display order for all 11 ranking methods
  ord <- c(
    "PRIES", "Joint OLS", "NNLS+L2", "LASSO", "Elastic Net",
    "CytoSig (z)", "Lignature (Pearson)", "Lignature (lasso)", "Lignature (ridge)",
    "NicheNet v2", "Independent"
  )
  short_lbl <- c(
    "PRIES"               = "PRIES",
    "Joint OLS"           = "Joint OLS",
    "NNLS+L2"             = "NNLS+L2",
    "LASSO"               = "LASSO",
    "Elastic Net"         = "Elastic Net",
    "CytoSig (z)"         = "CytoSig (z)",
    "Lignature (Pearson)" = "Lig. (Pearson)",
    "Lignature (lasso)"   = "Lig. (lasso)",
    "Lignature (ridge)"   = "Lig. (ridge)",
    "NicheNet v2"         = "NicheNet v2",
    "Independent"         = "Independent"
  )

  m_df <- m_df[match(ord, m_df$display_name), , drop = FALSE]
  m_df$y <- rev(seq_len(nrow(m_df)))
  m_df$lbl <- unname(short_lbl[m_df$display_name])

  # Map F2b_paired comparator -> display_name
  comp_map <- setNames(m_df$display_name, m_df$method)
  t1_p <- p_df[p_df$metric == "top1", , drop = FALSE]
  t1_p$display_name <- unname(comp_map[t1_p$comparator])
  t1_p <- t1_p[match(ord[-1], t1_p$display_name), , drop = FALSE]
  t1_p$y <- rev(seq_len(nrow(m_df)))[-1]

  # Panel 2b: Paired Top-1 difference (PRIES - comparator, pp)
  p_2b <- ggplot(t1_p, aes(y = y)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10.55, ymax = 11.45,
             fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 6.5, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = PAL$muted, linewidth = 0.32, linetype = "dashed") +
    geom_point(data = data.frame(x = 0, y = 11), aes(x = x, y = y),
               shape = 16, colour = PAL$pries, size = 2.0, inherit.aes = FALSE) +
    geom_segment(aes(x = lo * 100, xend = hi * 100, y = y, yend = y, colour = display_name),
                 linewidth = 0.52, lineend = "round") +
    geom_point(aes(x = mean * 100, colour = display_name, shape = display_name), size = 2.0) +
    geom_text(
      data = t1_p[t1_p$display_name %in% c("Joint OLS", "CytoSig (z)", "NicheNet v2"), , drop = FALSE],
      aes(x = ifelse(mean < 0, lo * 100 - 0.5, hi * 100 + 1.0),
          y = y, hjust = ifelse(mean < 0, 1, 0),
          label = fmt_minus(sprintf("%+.1f", mean * 100))),
      size = 1.95, fontface = "bold", colour = PAL$ink, family = "Arial"
    ) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(-12.8, 24.5), breaks = c(-10, 0, 10, 20),
                       labels = function(v) fmt_minus(as.character(v))) +
    scale_y_continuous(limits = c(0.45, 11.55), breaks = rev(seq_len(11)),
                       labels = unname(short_lbl[ord]), expand = c(0, 0)) +
    labs(title = NULL, x = "\u0394Top-1 (pp)", y = NULL, tag = "b") +
    theme_pries() +
    theme(
      axis.text.y = element_text(size = 6.5, colour = PAL$ink),
      plot.margin = margin(2.0, 1.5, 2.0, 1.8, unit = "mm")
    )

  # Panel 2c(i): Top-1 (%)
  p_2c_t1 <- ggplot(m_df, aes(y = y)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10.55, ymax = 11.45,
             fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 6.5, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_segment(aes(x = top1_lo * 100, xend = top1_hi * 100, y = y, yend = y, colour = display_name),
                 linewidth = 0.52, lineend = "round") +
    geom_point(aes(x = top1 * 100, colour = display_name, shape = display_name), size = 2.0) +
    geom_text(
      data = m_df[m_df$display_name %in% c("PRIES", "CytoSig (z)", "Joint OLS"), , drop = FALSE],
      aes(x = top1_lo * 100 - 1.2, y = y, label = sprintf("%.1f", top1 * 100),
          fontface = ifelse(display_name == "PRIES", "bold", "plain")),
      hjust = 1, size = 1.95, colour = PAL$ink, family = "Arial"
    ) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(43, 69), breaks = c(45, 55, 65)) +
    scale_y_continuous(limits = c(0.45, 11.55), breaks = rev(seq_len(11)), expand = c(0, 0)) +
    labs(title = NULL, x = "Top-1 (%) \u2191", y = NULL, tag = "c") +
    theme_pries() +
    theme(
      plot.title        = element_text(size = 8.0, face = "bold", hjust = 0.25, margin = margin(b = 2.2)),
      plot.tag.position = "topleft",
      axis.text.y       = element_blank(),
      axis.ticks.y      = element_blank(),
      axis.line.y       = element_blank(),
      plot.margin       = margin(2.0, 1.2, 2.0, 2.8, unit = "mm")
    )

  # Panel 2c(ii): MRR
  p_2c_mrr <- ggplot(m_df, aes(y = y)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10.55, ymax = 11.45,
             fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 6.5, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_segment(aes(x = mrr_lo, xend = mrr_hi, y = y, yend = y, colour = display_name),
                 linewidth = 0.52, lineend = "round") +
    geom_point(aes(x = mrr, colour = display_name, shape = display_name), size = 2.0) +
    geom_text(
      data = m_df[m_df$display_name %in% c("PRIES", "CytoSig (z)"), , drop = FALSE],
      aes(x = mrr_lo - 0.008, y = y, label = sprintf("%.3f", mrr),
          fontface = ifelse(display_name == "PRIES", "bold", "plain")),
      hjust = 1, size = 1.95, colour = PAL$ink, family = "Arial"
    ) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(0.60, 0.80), breaks = c(0.65, 0.70, 0.75)) +
    scale_y_continuous(limits = c(0.45, 11.55), breaks = rev(seq_len(11)), expand = c(0, 0)) +
    labs(title = NULL, x = "MRR \u2191", y = NULL) +
    theme_pries() +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_blank(),
      axis.text.x  = element_text(size = 6.3),
      plot.margin  = margin(2.0, 2.2, 2.0, 1.2, unit = "mm")
    )

  list(b = p_2b, c1 = p_2c_t1, c2 = p_2c_mrr)
}

# --- Panel 2d: 23-Cytokine Fixed-Reference Transfer Forest Plot --------------
build_2d <- function() {
  df <- read_panel_tsv(
    "F2d_ligand_forest.tsv",
    c("ligand", "n_studies", "delta_vs_wrong", "lo_wrong", "hi_wrong", "median_r_fixed")
  )
  df <- df[order(df$delta_vs_wrong, decreasing = TRUE), , drop = FALSE]
  df$y   <- seq_len(nrow(df))
  df$lbl <- sprintf("%s (%d)", df$ligand, df$n_studies)

  ggplot(df, aes(y = y)) +
    geom_vline(xintercept = 0, colour = PAL$muted, linewidth = 0.32, linetype = "dashed") +
    geom_segment(aes(x = lo_wrong, xend = hi_wrong, y = y, yend = y),
                 colour = "#6C8090", linewidth = 0.42, lineend = "round") +
    geom_point(aes(x = delta_vs_wrong, colour = median_r_fixed), shape = 16, size = 2.1) +
    scale_colour_gradientn(
      guide = guide_colourbar(display="rectangles", nbin=300),
      colours = c("#E8CFA8", "#9AD4DE", "#389CC3", "#126A8F"),
      limits  = c(0, 0.75), oob = squish,
      breaks  = c(0.2, 0.4, 0.6), name = "Med. r"
    ) +
    scale_x_continuous(limits = c(-0.21, 0.085), breaks = c(-0.2, -0.1, 0),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    scale_y_continuous(limits = c(0.4, nrow(df) + 0.6), breaks = df$y, labels = df$lbl,
                       expand = c(0, 0)) +
    labs(title = NULL, x = "\u0394MSE vs wrong ligand \u2193", y = NULL) +
    theme_pries() +
    theme(
      axis.text.y     = element_text(size = 6.2, colour = PAL$ink),
      legend.position      = "top",
      legend.justification = "center",
      legend.location      = "panel",
      legend.title         = element_text(size = 6.1, face = "bold", colour = PAL$ink),
      legend.text          = element_text(size = 5.8, colour = PAL$ink),
      legend.key.height    = unit(1.7, "mm"),
      legend.key.width     = unit(7.5, "mm"),
      legend.margin        = margin(t = 0, b = -2.0),
      plot.margin          = margin(1.0, 2.0, 1.2, 1.8, unit = "mm")
    )
}

# --- Panel 2e: Fixed-Reference Control Win Rates (Borderless Bars) -----------
build_2e <- function() {
  df <- read_panel_tsv("F2e_control_wins.tsv", c("section", "comparison", "win_unit"))
  df <- df[df$section == "TaskA_global", , drop = FALSE]
  lbl_map <- c(
    "vs Shuffled genes" = "Shuffled",
    "vs Wrong ligand"   = "Wrong",
    "vs Zero baseline"  = "Zero"
  )
  df$lbl <- unname(lbl_map[df$comparison])
  df$lbl <- factor(df$lbl, levels = c("Zero", "Wrong", "Shuffled"))
  df$y   <- as.numeric(df$lbl)
  df$pct <- df$win_unit * 100

  bar_cols <- c("Shuffled" = PAL$pries, "Wrong" = PAL$nnls, "Zero" = PAL$lasso)

  ggplot(df, aes(y = y)) +
    geom_vline(xintercept = 50, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y - 0.28, ymax = y + 0.28, fill = lbl), colour = NA) +
    geom_text(aes(x = pct + 1.8, y = y, label = sprintf("%.1f%%", pct)),
              hjust = 0, size = 2.15, fontface = "bold", colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = bar_cols) +
    scale_x_continuous(limits = c(0, 130), breaks = c(0, 50, 100), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, 3.6), breaks = 1:3, labels = levels(df$lbl), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = NULL, x = "Wins (%) \u2191", y = NULL) +
    theme_pries() +
    theme(plot.margin = margin(1.0, 3.2, 1.2, 1.8, unit = "mm"))
}

# --- Panel 2f: Held-Out Gene Agreement (Borderless Violins, Zero Line Chart) -
build_2f <- function() {
  df <- read_panel_tsv("F2f_agreement.tsv", c("r_wrong", "r_fixed", "r_conditional"))
  long <- rbind(
    data.frame(grp = "Wrong",       r = df$r_wrong),
    data.frame(grp = "Fixed",       r = df$r_fixed),
    data.frame(grp = "Conditional", r = df$r_conditional)
  )
  long$grp <- factor(long$grp, levels = c("Wrong", "Fixed", "Conditional"))
  meds <- aggregate(r ~ grp, long, median, na.rm = TRUE)
  q25  <- aggregate(r ~ grp, long, quantile, probs = 0.25, na.rm = TRUE)
  q75  <- aggregate(r ~ grp, long, quantile, probs = 0.75, na.rm = TRUE)
  sum_df <- data.frame(grp = meds$grp, med = meds$r, q25 = q25$r, q75 = q75$r)

  v_cols <- c("Wrong" = "#C5D0D8", "Fixed" = "#8ED4C2", "Conditional" = "#85CBE4")

  ggplot(long, aes(x = grp, y = r, fill = grp)) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_violin(colour = NA, width = 0.78, alpha = 0.85, trim = TRUE) +
    geom_segment(data = sum_df, aes(x = grp, xend = grp, y = q25, yend = q75),
                 colour = PAL$ink, linewidth = 0.75, inherit.aes = FALSE) +
    geom_point(data = sum_df, aes(x = grp, y = med),
               shape = 21, fill = PAL$white, colour = PAL$ink, size = 2.0, stroke = 0.55,
               inherit.aes = FALSE) +
    geom_text(data = sum_df, aes(x = grp, y = 0.96, label = sprintf("%.2f", med)),
              size = 2.15, fontface = "bold", colour = PAL$ink, family = "Arial",
              inherit.aes = FALSE) +
    scale_fill_manual(values = v_cols) +
    scale_x_discrete(labels = c("Wrong", "Fixed", "Cond.")) +
    scale_y_continuous(limits = c(-0.4, 1.04), breaks = c(-0.3, 0, 0.3, 0.6, 0.9),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    labs(title = NULL, x = NULL, y = "Pearson r") +
    theme_pries() +
    theme(plot.margin = margin(1.0, 1.6, 1.2, 1.6, unit = "mm"))
}

# --- Panel 2g: LOSO Error Decomposition + Open-Axis Dot-CI Zoom --------------
build_2g <- function() {
  df <- read_panel_tsv(
    "F2g_projection.tsv",
    c("dataset", "method_id", "method", "total_mse",
      "outside_mse", "within_mse", "within_mse_lo", "within_mse_hi")
  )
  loso <- df[df$dataset == "LOSO" & df$method_id %in% c("Independent", "Joint_OLS", "Ridge"), , drop = FALSE]
  ord <- c("Independent", "Joint OLS", "PRIES")
  loso <- loso[match(ord, loso$method), , drop = FALSE]
  loso$method <- factor(loso$method, levels = rev(ord))
  out_val <- loso$outside_mse[1]

  stacked <- rbind(
    data.frame(method = loso$method, comp = "Outside-ref.",
               xmin = 0, xmax = loso$outside_mse),
    data.frame(method = loso$method, comp = "Within-ref.",
               xmin = loso$outside_mse, xmax = loso$outside_mse + loso$within_mse)
  )
  stacked$y <- as.numeric(stacked$method)

  p_left <- ggplot(stacked) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.28, ymax = y + 0.28, fill = comp), colour = NA) +
    geom_vline(xintercept = out_val, colour = PAL$ink, linewidth = 0.32, linetype = "dashed") +
    geom_text(data = loso,
              aes(x = total_mse + 0.008, y = as.numeric(method),
                  label = sprintf("%.4f", total_mse),
                  fontface = ifelse(method == "PRIES", "bold", "plain")),
              hjust = 0, size = 2.1, colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = c("Outside-ref." = PAL$outside, "Within-ref." = PAL$within)) +
    scale_x_continuous(limits = c(0, 0.42), breaks = c(0, 0.1, 0.2, 0.3, 0.4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 3.55), breaks = 1:3, labels = levels(loso$method), expand = c(0, 0)) +
    labs(title = NULL, x = "Total MSE \u2193", y = NULL) +
    theme_pries() +
    theme(
      legend.position   = "bottom",
      legend.text       = element_text(size = 6.2),
      legend.key.size   = unit(2.3, "mm"),
      legend.margin     = margin(t = -3.0, b = -1.0),
      plot.margin       = margin(1.2, 1.6, 1.0, 1.8, unit = "mm")
    )

  # Right zoom: clean borderless dot + 95% CI (eliminates fat-bar mismatch & dashed box!)
  z_df <- loso[loso$method %in% c("Joint OLS", "PRIES"), , drop = FALSE]
  z_df$method <- factor(z_df$method, levels = c("PRIES", "Joint OLS"))
  z_df$y <- as.numeric(z_df$method)

  p_zoom <- ggplot(z_df, aes(y = y)) +
    geom_rect(aes(xmin = 0, xmax = within_mse, ymin = y - 0.24, ymax = y + 0.24, fill = method),
              colour = NA, alpha = 0.42) +
    geom_segment(aes(x = within_mse_lo, xend = within_mse_hi, y = y, yend = y, colour = method),
                 linewidth = 0.70, lineend = "round") +
    geom_point(aes(x = within_mse, colour = method, shape = method), size = 2.4) +
    geom_text(aes(x = within_mse_hi + 0.00018, y = y, label = sprintf("%.5f", within_mse),
                  fontface = ifelse(method == "PRIES", "bold", "plain")),
              hjust = 0, size = 2.05, colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = method_bar_fill) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(0, 0.0056), breaks = c(0, 0.002, 0.004),
                       labels = c("0", "0.002", "0.004"), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 2.55), breaks = 1:2, labels = levels(z_df$method), expand = c(0, 0)) +
    labs(title = NULL, x = "Within-ref. MSE \u2193", y = NULL) +
    theme_pries() +
    theme(
      plot.title  = element_text(size = 7.4, face = "bold", colour = PAL$mid),
      plot.margin = margin(2.0, 2.0, 2.0, 1.2, unit = "mm")
    )

  list(left = p_left, zoom = p_zoom)
}
