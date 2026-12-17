# ==============================================================================
# panels_fig4.R
# scatter (17,083 gene pairs), biological Tgfb1 cell/membrane network, clean
# equivalent-fit weights & 1:1 scatter, and dot-only identifiability.
# ==============================================================================

cell_blob <- function(cx, cy, rx, ry, n = 80, wobble = 0.08, phase = 0) {
  th <- seq(0, 2 * pi, length.out = n)
  r  <- 1 + wobble * sin(3 * th + phase) + (wobble * 0.5) * cos(5 * th - phase)
  data.frame(x = cx + rx * r * cos(th), y = cy + ry * r * sin(th))
}

# --- Panel 4a: Known Receptor State (Luminous Bars + Fold Dots + Brackets) ---
build_4a <- function() {
  f_df <- read_panel_tsv("F4a_folds.tsv", c("cell", "fold", "method", "MSE"))
  m_df <- read_panel_tsv("F4a_means.tsv", c("cell", "method", "mean", "relative_change_pct"))

  m_ord <- c("Common Q1", "State gate", "Estimated QR")
  m_lbl <- c("Common", "Gate", "QR")
  f_df$method <- factor(f_df$method, levels = m_ord)
  m_df$method <- factor(m_df$method, levels = m_ord)
  f_df$cell   <- factor(f_df$cell, levels = c("BMMC", "BMB"))
  m_df$cell   <- factor(m_df$cell, levels = c("BMMC", "BMB"))

  # Slight deterministic x-jitter for the 3 folds
  f_df$x_pt <- as.numeric(f_df$method) + c(-0.08, 0.0, 0.08)[f_df$fold]
  m_fills <- c("Common Q1" = "#DCE6EE", "State gate" = PAL$pries, "Estimated QR" = PAL$lasso)

  brk <- m_df[m_df$method == "State gate", , drop = FALSE]
  brk$y_top <- ifelse(brk$cell == "BMMC", 0.305, 0.145)
  brk$lbl   <- fmt_minus(sprintf("%.1f%%", brk$relative_change_pct))

  ggplot() +
    geom_col(data = m_df, aes(x = method, y = mean, fill = method), width = 0.58, colour = NA) +
    geom_line(data = f_df, aes(x = x_pt, y = MSE, group = fold), colour = "#7D91A0", linewidth = 0.35) +
    geom_point(data = f_df, aes(x = x_pt, y = MSE, fill = method),
               shape = 21, colour = PAL$ink, size = 1.9, stroke = 0.42) +
    # Clean bracket Common -> Gate
    geom_segment(data = brk, aes(x = 1, xend = 2, y = y_top, yend = y_top), colour = PAL$ink, linewidth = 0.35) +
    geom_segment(data = brk, aes(x = 1, xend = 1, y = y_top - 0.012, yend = y_top), colour = PAL$ink, linewidth = 0.35) +
    geom_segment(data = brk, aes(x = 2, xend = 2, y = y_top - 0.012, yend = y_top), colour = PAL$ink, linewidth = 0.35) +
    geom_text(data = brk, aes(x = 1.5, y = y_top + 0.018, label = lbl),
              size = 2.1, fontface = "bold", colour = PAL$pries_dk, family = "Arial") +
    facet_wrap(~cell, nrow = 1) +
    scale_fill_manual(values = m_fills) +
    scale_x_discrete(labels = m_lbl) +
    scale_y_continuous(limits = c(0, 0.35), breaks = c(0, 0.1, 0.2, 0.3), expand = c(0, 0)) +
    labs(title = NULL, x = NULL, y = "WT \u2212 KO MSE") +
    theme_pries() +
    theme(panel.spacing.x = unit(4.0, "mm"), plot.margin = margin(1.8, 2.2, 1.8, 1.8, unit = "mm"))
}

# --- Panel 4b: Dense 2D Gene-Level WT-KO Agreement (17,083 Pairs!) -----------
build_4b <- function() {
  df <- read_panel_tsv("S5_scatter.tsv", c("cell", "observed", "predicted", "r"))
  pts <- df

  r_bmmc <- df$r[df$cell == "BMMC"][1]
  r_bmb  <- df$r[df$cell == "BMB"][1]

  ggplot(pts, aes(x = predicted, y = observed, colour = cell)) +
    geom_abline(slope = 1, intercept = 0, colour = PAL$muted, linewidth = 0.35, linetype = "dashed") +
    geom_point(shape = 16, size = 0.53, alpha = 0.20) +
    annotate("text", x = -3.6, y = 6.2, label = sprintf("BMMC: r = %.2f", r_bmmc),
             hjust = 0, size = 2.1, fontface = "bold", colour = PAL$pries_dk, family = "Arial") +
    annotate("text", x = -3.6, y = 5.1, label = sprintf("BMB: r = %.2f", r_bmb),
             hjust = 0, size = 2.1, fontface = "bold", colour = PAL$loss_dk, family = "Arial") +
    scale_colour_manual(values = c("BMMC" = PAL$pries, "BMB" = PAL$indep_nn)) +
    scale_x_continuous(limits = c(-3.8, 5.25), breaks = c(-4, -2, 0, 2, 4, 6),
                       labels = function(v) fmt_minus(as.character(v))) +
    scale_y_continuous(limits = c(-4.0, 6.8), breaks = c(-4, -2, 0, 2, 4, 6),
                       labels = function(v) fmt_minus(as.character(v))) +
    labs(title = NULL, x = "Predicted WT \u2212 KO", y = "Observed WT \u2212 KO") +
    theme_pries() +
    theme(plot.margin = margin(1.8, 2.2, 1.8, 1.8, unit = "mm"))
}

# --- Panel 4c: Biological Tgfb1 Candidate Network (Cells + Membrane, 1-9) ----
build_4c <- function() {
  ch <- read_panel_tsv(
    "F4c_d_channels.tsv",
    c("channel", "sender", "receiver", "ligand", "receptor", "short_label")
  )
  ch <- ch[order(ch$channel), , drop = FALSE]

  rec_levels <- c("Tgfbr1_Tgfbr2", "Eng", "Itgb1", "Itgb5", "Acvrl1")
  rec_labels <- c("Tgfbr1/2", "Eng", "Itgb1", "Itgb5", "Acvrl1")
  rec_y      <- setNames(c(5.0, 4.0, 3.0, 2.0, 1.0), rec_levels)
  snd_y      <- c("MG" = 4.25, "OL" = 1.75)

  mg_cell <- cell_blob(0.14, 4.25, 0.11, 0.56, wobble = 0.08, phase = 0.4)
  ol_cell <- cell_blob(0.14, 1.75, 0.11, 0.54, wobble = 0.09, phase = 1.8)

  mem_y  <- seq(0.55, 5.45, length.out = 90)
  mem_x  <- 0.79 - 0.035 * cos((mem_y - 3.0) / 2.45 * pi / 2)
  mem_df <- data.frame(x = mem_x, y = mem_y)

  rec_x  <- 0.79 - 0.035 * cos((unname(rec_y) - 3.0) / 2.45 * pi / 2)
  rec_df <- data.frame(x = rec_x, y = unname(rec_y), lbl = rec_labels, stringsAsFactors = FALSE)

  edges <- data.frame(
    channel  = ch$channel,
    sender   = ch$sender,
    receptor = ch$receptor,
    x0       = 0.25,
    y0       = unname(snd_y[ch$sender]),
    x1       = unname(setNames(rec_x, rec_levels)[ch$receptor]) - 0.025,
    y1       = unname(rec_y[ch$receptor]),
    is_ch1   = ch$channel == 1,
    stringsAsFactors = FALSE
  )
  t_pos <- c(0.45, 0.58, 0.44, 0.80, 0.84, 0.29, 0.67, 0.48, 0.30)
  edges$bx  <- edges$x0 + t_pos * (edges$x1 - edges$x0)
  edges$by  <- edges$y0 + t_pos * (edges$y1 - edges$y0)
  edges$col <- ifelse(edges$is_ch1, PAL$pries_dk,
                      ifelse(edges$sender == "MG", PAL$pries, PAL$nnls_dk))
  edges$lw  <- ifelse(edges$is_ch1, 0.85, 0.42)

  y_fork <- data.frame(x_stem = rec_df$x - 0.022, x_mem = rec_df$x + 0.005, y = rec_df$y)

  ggplot() +
    annotate("polygon", x = c(mem_x, 1.24, 1.24), y = c(mem_y, 5.45, 0.55),
             fill = "#EEF8F5", colour = NA) +
    geom_path(data = mem_df, aes(x = x, y = y), colour = PAL$nnls_dk, linewidth = 1.1) +
    geom_path(data = mem_df, aes(x = x + 0.016, y = y), colour = PAL$nnls_lt, linewidth = 0.45) +
    geom_segment(data = y_fork, aes(x = x_stem, xend = x_mem, y = y, yend = y),
                 colour = PAL$nnls_dk, linewidth = 0.65) +
    geom_polygon(data = mg_cell, aes(x = x, y = y), fill = PAL$pries_lt, colour = PAL$pries_dk, linewidth = 0.45) +
    geom_polygon(data = ol_cell, aes(x = x, y = y), fill = PAL$nnls_lt,  colour = PAL$nnls_dk,  linewidth = 0.45) +
    annotate("text", x = 0.14, y = 4.25, label = "MG", size = 2.4, fontface = "bold", colour = PAL$pries_dk, family = "Arial") +
    annotate("text", x = 0.14, y = 1.75, label = "OL", size = 2.4, fontface = "bold", colour = PAL$nnls_dk,  family = "Arial") +
    annotate("text", x = 0.14, y = 3.00, label = "Tgfb1", size = 2.35, fontface = "bold.italic", colour = PAL$ink, family = "Arial") +
    annotate("text", x = 0.69, y = 5.66, label = "Receiver MG", hjust = 0, size = 2.1, fontface = "bold", colour = PAL$nnls_dk, family = "Arial") +
    geom_segment(data = edges, aes(x = x0, y = y0, xend = x1, yend = y1),
                 colour = edges$col, linewidth = edges$lw,
                 arrow = arrow(length = unit(1.15, "mm"), type = "closed")) +
    geom_point(data = edges, aes(x = bx, y = by), shape = 21, fill = PAL$white, colour = edges$col, size = 3.2, stroke = 0.42) +
    geom_text(data = edges, aes(x = bx, y = by, label = channel), size = 1.96, fontface = "bold", colour = PAL$ink, family = "Arial") +
    geom_text(data = rec_df, aes(x = x + 0.035, y = y, label = lbl),
              hjust = 0, size = 2.05, fontface = ifelse(rec_df$lbl == "Tgfbr1/2", "bold", "plain"),
              colour = PAL$ink, family = "Arial") +
    scale_x_continuous(limits = c(0.0, 1.24), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 5.90), expand = c(0, 0)) +
    labs(title = NULL) +
    theme_void(base_family = "Arial") +
    theme(
      plot.title        = element_text(size = 8.0, face = "bold", colour = PAL$ink, hjust = 0.18, margin = margin(b = 2.0)),
      plot.tag          = element_text(family = "Arial", colour = PAL$ink, size = 10.2, face = "bold"),
      plot.tag.position = "topleft",
      plot.margin       = margin(1.8, 1.0, 1.8, 1.8, unit = "mm")
    )
}

# --- Panel 4d: Signed Channel Weights + Matched 1:1 Fitted Values ------------
build_4d <- function() {
  ch <- read_panel_tsv("F4c_d_channels.tsv", c("channel", "w", "w_alt", "short_label", "w_sender_sum"))
  ch <- ch[order(ch$channel), , drop = FALSE]
  ch$y <- 10 - ch$channel
  ch$row_lbl <- sprintf("#%d %s", ch$channel, ch$short_label)
  ch$moved <- abs(ch$w_alt - ch$w) > 1e-6
  mg_sum <- ch$w_sender_sum[ch$channel == 1]

  p_w <- ggplot(ch, aes(y = y)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 4.55, ymax = 9.45, fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 4.55, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = PAL$muted, linewidth = 0.30, linetype = "dashed") +
    geom_segment(data = ch[ch$moved, , drop = FALSE], aes(x = w, xend = w_alt, y = y, yend = y),
                 colour = "#95A8B6", linewidth = 0.62) +
    geom_point(aes(x = w), shape = 16, colour = PAL$pries, size = 2.35) +
    geom_point(aes(x = w_alt), shape = 23, fill = NA, colour = PAL$loss, size = 2.6, stroke = 0.65) +
    annotate("segment", x = 0.96, xend = 0.96, y = 5.0, yend = 8.65, colour = PAL$pries_dk, linewidth = 0.38) +
    annotate("segment", x = 0.92, xend = 0.96, y = 8.65, yend = 8.65, colour = PAL$pries_dk, linewidth = 0.38) +
    annotate("segment", x = 0.92, xend = 0.96, y = 5.0,  yend = 5.0,  colour = PAL$pries_dk, linewidth = 0.38) +
    annotate("text", x = 0.91, y = 6.85, label = sprintf("\u03a3(1\u20135)\n%.5f", mg_sum),
             hjust = 1, vjust = 0.5, size = 2.0, colour = PAL$pries_dk, fontface = "bold", family = "Arial", lineheight = 1.05) +
    annotate("point", x = 0.25, y = 2.9, shape = 16, colour = PAL$pries, size = 2.0) +
    annotate("text",  x = 0.33, y = 2.9, label = "Min-norm", hjust = 0, size = 2.05, colour = PAL$ink, family = "Arial") +
    annotate("point", x = 0.25, y = 1.85, shape = 23, fill = NA, colour = PAL$loss, size = 2.25, stroke = 0.62) +
    annotate("text",  x = 0.33, y = 1.85, label = "Null-shifted", hjust = 0, size = 1.98, colour = PAL$ink, family = "Arial") +
    scale_x_continuous(limits = c(-0.36, 1.04), breaks = c(-0.3, 0, 0.3, 0.6, 0.9),
                       labels = c("\u22120.3", "0", "0.3", "0.6", "0.9")) +
    scale_y_continuous(limits = c(0.45, 9.60), breaks = ch$y, labels = ch$row_lbl, expand = c(0, 0)) +
    labs(title = NULL, x = "Signed coefficient", y = NULL) +
    theme_pries() +
    theme(axis.text.y = element_text(size = 6.3, colour = PAL$ink), plot.margin = margin(1.7, 1.4, 1.8, 2.4, unit = "mm"))

  pairs <- read_panel_tsv("F4d_fit_pairs.tsv", c("Jw", "Jw_alt"))
  diag  <- read_panel_tsv("F4d_diagnostic.tsv", c("max_abs_case_difference", "rows"))
  key   <- paste(round(pairs$Jw, 3), round(pairs$Jw_alt, 3), sep = "_")
  pts   <- pairs[!duplicated(key), c("Jw", "Jw_alt"), drop = FALSE]
  mantissa <- diag$max_abs_case_difference[1] / 1e-15

  lim  <- c(-0.35, 0.20)
  brks <- c(-0.3, -0.1, 0.1)

  p_fit <- ggplot(pts, aes(x = Jw, y = Jw_alt)) +
    geom_abline(slope = 1, intercept = 0, colour = PAL$rule, linewidth = 0.45, linetype = "dashed") +
    geom_point(shape = 16, colour = PAL$pries, size = 1.45, alpha = 0.85) +
    annotate("text", x = -0.345, y = 0.19,
             label = "max~'|'*Delta*'|'", parse = TRUE,
             hjust = 0, vjust = 1, size = 1.95, fontface = "bold",
             colour = PAL$pries_dk, family = "Arial") +
    annotate("text", x = -0.345, y = 0.127,
             label = sprintf("'='~%.2f%%*%%10^-15", mantissa), parse = TRUE,
             hjust = 0, vjust = 1, size = 1.95, fontface = "bold",
             colour = PAL$pries_dk, family = "Arial") +
    scale_x_continuous(limits = lim, breaks = brks, labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    scale_y_continuous(limits = lim, breaks = brks, labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    labs(title = NULL, x = expression("Min-norm fit ("*log[2]*"CPM)"), y = "Null-shifted fit") +
    theme_pries() +
    theme(plot.margin = margin(1.8, 1.6, 1.8, 1.4, unit = "mm"))

  (p_w | (p_fit + coord_fixed(ratio = 1))) + plot_layout(widths = c(0.96, 1.32))
}

# --- Panel 4e: Output Identifiability (Clean Dots + Threshold, No Red Bars) --
build_4e <- function() {
  df <- read_panel_tsv("F4e_output.tsv", c("selector", "max_relative_null_projection", "identifiable"))
  lbl_map <- c("MG_ligand" = "MG ligand\n(1\u20135)", "MG_receptor" = "Tgfbr2\n(1+6)", "one_edge" = "Single edge\n(1)")
  ord <- c("MG_ligand", "MG_receptor", "one_edge")
  df  <- df[match(ord, df$selector), , drop = FALSE]
  df$y <- c(3, 2, 1)
  df$row_lbl <- unname(lbl_map[df$selector])
  df$is_id   <- tolower(as.character(df$identifiable)) == "true"
  df$val_lbl <- ifelse(df$is_id, sprintf("%.2f %%*%% 10^-15",df$max_relative_null_projection * 1e15), sprintf("'%0.3f'", df$max_relative_null_projection))

  ggplot(df, aes(y = y)) +
    annotate("rect", xmin = 1e-16, xmax = 1e-10, ymin = 0.45, ymax = 3.55, fill = PAL$bg_tint, colour = NA) +
    geom_vline(xintercept = 1e-10, colour = PAL$ink, linewidth = 0.35, linetype = "dashed") +
    annotate("text", x = 1.6e-16, y = 3.43, label = "Unique", hjust = 0, vjust = 0.5,
             size = 1.9, fontface = "bold", colour = PAL$pries_dk, family = "Arial") +
    annotate("text", x = 3.0, y = 3.43, label = "Ambiguous", hjust = 1, vjust = 0.5,
             size = 1.9, fontface = "bold", colour = PAL$loss_dk, family = "Arial") +
    geom_segment(data = df[df$is_id, , drop = FALSE],
                 aes(x = max_relative_null_projection * 8, xend = 3.2e-10, y = y, yend = y),
                 colour = PAL$pries_dk, linewidth = 0.32) +
    geom_point(aes(x = max_relative_null_projection, colour = is_id, shape = is_id), size = 2.85) +
    geom_text(aes(x = ifelse(is_id, 4.5e-10, 0.55), y = ifelse(is_id, y, y + 0.30), label = val_lbl,
                  hjust = ifelse(is_id, 0, 1), colour = is_id),
              parse = TRUE, size = 1.95, fontface = "bold", family = "Arial") +
    scale_colour_manual(values = c("TRUE" = PAL$pries_dk, "FALSE" = PAL$loss)) +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 18)) +
    scale_x_log10(limits = c(1e-16, 5.0), breaks = c(1e-15, 1e-10, 1e-5, 1),
                  labels = expression(10^-15, 10^-10, 10^-5, 1)) +
    scale_y_continuous(limits = c(0.45, 3.55), breaks = df$y, labels = df$row_lbl, expand = c(0, 0)) +
    labs(title = NULL, x = "Null projection", y = NULL) +
    theme_pries() +
    theme(axis.text.y = element_text(size = 6.3, colour = PAL$ink, lineheight = 1.02),
          plot.margin = margin(1.2, 1.8, 1.2, 1.2, unit = "mm"))
}

# --- Panel 4f: Tissue Single-Profile OLS (Luminous Vertical Bars + Raw Dots) -
build_4f <- function() {
  lib <- read_panel_tsv("F4f_library.tsv", c("arm", "pct_OLS", "pct_Shuffled"))
  arm <- read_panel_tsv("F4f_arms.tsv", c("arm", "pct_OLS", "pct_shuffled"))

  arm_lbl <- c("CD11b" = "Areg\u2192AS", "GFAP" = "Egfr\u2192AS",
               "IL33"  = "Il33\u2192MG", "ST2"  = "ST2\u2192MG")
  ord <- c("CD11b", "GFAP", "IL33", "ST2")
  arm$arm_f <- factor(unname(arm_lbl[arm$arm]), levels = unname(arm_lbl[ord]))
  lib$arm_f <- factor(unname(arm_lbl[lib$arm]), levels = unname(arm_lbl[ord]))

  bars <- rbind(
    data.frame(arm_f = arm$arm_f, grp = "Single-profile OLS", val = arm$pct_OLS),
    data.frame(arm_f = arm$arm_f, grp = "Shuffled",           val = arm$pct_shuffled)
  )
  pts <- rbind(
    data.frame(arm_f = lib$arm_f, grp = "Single-profile OLS", val = lib$pct_OLS),
    data.frame(arm_f = lib$arm_f, grp = "Shuffled",           val = lib$pct_Shuffled)
  )
  bars$grp <- factor(bars$grp, levels = c("Single-profile OLS", "Shuffled"))
  pts$grp  <- factor(pts$grp,  levels = c("Single-profile OLS", "Shuffled"))
  pts$x_pt <- as.numeric(pts$arm_f) + ifelse(pts$grp == "Single-profile OLS", -0.18, 0.18) +
    ave(pts$val, paste(pts$arm_f, pts$grp), FUN = function(v) det_offset(v, 0.06))

  ggplot() +
    geom_hline(yintercept = 0, colour = PAL$ink, linewidth = 0.30) +
    geom_col(data = bars, aes(x = arm_f, y = val, fill = grp),
             position = position_dodge(width = 0.72), width = 0.62, colour = NA) +
    geom_point(data = pts, aes(x = x_pt, y = val, fill = grp),
               shape = 21, colour = PAL$ink, size = 1.65, stroke = 0.40) +
    geom_text(data = arm, aes(x = arm_f, y = 0.64, label = fmt_minus(sprintf("%.2f%%", pct_OLS))),
              size = 1.98, fontface = "bold", colour = PAL$pries_dk, family = "Arial") +
    scale_fill_manual(values = c("Single-profile OLS" = PAL$pries, "Shuffled" = "#DCE6EE")) +
    scale_y_continuous(limits = c(-4.4, 1.12), breaks = c(-4, -2, 0),
                       labels = function(v) fmt_minus(as.character(v))) +
    labs(title = NULL, x = NULL, y = "\u0394MSE vs zero (%) \u2193") +
    theme_pries() +
    theme(
      legend.position = "top",
      legend.text     = element_text(size = 6.1),
      legend.key.size = unit(2.4, "mm"),
      legend.margin   = margin(b = -2.0),
      axis.text.x     = element_text(size = 6.4, colour = PAL$ink),
      plot.margin     = margin(1.8, 2.2, 1.8, 1.8, unit = "mm")
    )
}

# --- Panel 4g: Cross-Context Alignment (Luminous Vertical Bars + Raw Dots) ---
build_4g <- function() {
  df <- read_panel_tsv("F4g_context.tsv", c("check", "series", "spearman", "cosine"))
  chk_lbl <- c(
    "AREG_drops"    = "AREG\n(GSE218732)",
    "Il33_condKO"   = "Il33 cKO\n(GSE218732)",
    "ST2_condKO"    = "ST2 cKO\n(GSE218732)",
    "Il33_globalKO" = "Il33 KO\n(GSE109353)"
  )
  ord <- c("AREG_drops", "Il33_condKO", "ST2_condKO", "Il33_globalKO")
  df$chk_f <- factor(unname(chk_lbl[df$check]), levels = unname(chk_lbl[ord]))

  pts <- rbind(
    data.frame(chk_f = df$chk_f, grp = "Spearman", val = df$spearman),
    data.frame(chk_f = df$chk_f, grp = "Cosine",   val = df$cosine)
  )
  pts$grp  <- factor(pts$grp, levels = c("Spearman", "Cosine"))
  bars     <- aggregate(val ~ chk_f + grp, pts, mean)
  pts$x_pt <- as.numeric(pts$chk_f) + ifelse(pts$grp == "Spearman", -0.18, 0.18) +
    ave(pts$val, paste(pts$chk_f, pts$grp), FUN = function(v) det_offset(v, 0.05))

  ggplot() +
    geom_vline(xintercept = 3.5, colour = PAL$rule, linewidth = 0.42, linetype = "dashed") +
    geom_hline(yintercept = 0, colour = PAL$ink, linewidth = 0.30) +
    geom_col(data = bars, aes(x = chk_f, y = val, fill = grp),
             position = position_dodge(width = 0.72), width = 0.62, colour = NA) +
    geom_point(data = pts, aes(x = x_pt, y = val, fill = grp),
               shape = 21, colour = PAL$ink, size = 1.65, stroke = 0.40) +
    scale_fill_manual(values = c("Spearman" = PAL$ols, "Cosine" = PAL$nnls)) +
    scale_y_continuous(limits = c(-0.10, 0.34), breaks = c(-0.1, 0, 0.1, 0.2, 0.3),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    labs(title = NULL, x = NULL, y = "Alignment \u2191") +
    theme_pries() +
    theme(
      legend.position = "top",
      legend.text     = element_text(size = 6.1),
      legend.key.size = unit(2.4, "mm"),
      legend.margin   = margin(b = -2.0),
      axis.text.x     = element_text(size = 6.0, colour = PAL$ink, lineheight = 0.98),
      plot.margin     = margin(1.8, 2.2, 1.8, 1.8, unit = "mm")
    )
}
