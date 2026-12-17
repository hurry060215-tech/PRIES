# ==============================================================================
# panels_fig3.R
# ==============================================================================

# --- Panel 3a: Three Experimental Readouts From One Joint Fit -----------------
build_3a <- function() {
  df <- read_panel_tsv(
    "F3a_plot.tsv",
    c("method_id", "method", "endpoint", "contrast",
      "display_estimate", "display_lo95", "display_hi95")
  )

  y_map <- c(
    "Zero change"      = 10.6,
    "Fixed reference"  = 9.6,
    "PRIES"            = 8.0,
    "Joint OLS"        = 7.0,
    "NNLS+L2"          = 6.0,
    "LASSO"            = 5.0,
    "Elastic Net"      = 4.0,
    "Independent (NN)" = 3.0,
    "Independent"      = 2.0,
    "NicheNet v2"      = 1.0
  )
  y_breaks <- unname(y_map)
  y_labels <- names(y_map)

  df$y      <- unname(y_map[df$method])
  df$has_ci <- (df$display_hi95 - df$display_lo95) > 1e-9

  pries_comb <- df$display_estimate[df$method == "PRIES" & df$contrast == "YAB-Y0"]
  indnn_comb <- df$display_estimate[df$method == "Independent (NN)" & df$contrast == "YAB-Y0"]
  rel_drop   <- (1 - pries_comb / indnn_comb) * 100
  fixed_omit <- df$display_estimate[df$method == "Fixed reference" & df$contrast == "mean_two"]

  make_col <- function(sub_df, title_str, x_lab, x_lim, x_breaks,
                       show_y = FALSE, ref_vline = NULL,
                       na_rows = character(0), ann_df = NULL, extra_ann = NULL) {
    p <- ggplot(sub_df, aes(x = display_estimate, y = y)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.55, ymax = 8.45,
               fill = PAL$bg_tint, colour = NA) +
      geom_hline(yintercept = 8.80, colour = PAL$rule, linewidth = 0.38, linetype = "dashed")

    if (!is.null(ref_vline)) {
      p <- p + geom_vline(xintercept = ref_vline, colour = PAL$fixed,
                          linewidth = 0.34, linetype = "dotted")
    }
    if (length(na_rows) > 0) {
      na_df <- data.frame(y = unname(y_map[na_rows]), x = mean(x_lim), lbl = "\u2014")
      p <- p + geom_text(data = na_df, aes(x = x, y = y, label = lbl),
                         inherit.aes = FALSE, colour = PAL$muted, size = 2.4, family = "Arial")
    }
    ci_df <- sub_df[sub_df$has_ci, , drop = FALSE]
    if (nrow(ci_df) > 0) {
      p <- p + geom_segment(
        data = ci_df,
        aes(x = display_lo95, xend = display_hi95, y = y, yend = y, colour = method),
        linewidth = 0.55, lineend = "round"
      )
    }

    p <- p +
      geom_point(aes(colour = method, shape = method), size = 2.3) +
      scale_colour_manual(values = method_col) +
      scale_shape_manual(values = method_shape) +
      scale_x_continuous(limits = x_lim, breaks = x_breaks, expand = expansion(mult = c(0.02, 0.03))) +
      scale_y_continuous(limits = c(0.45, 11.20), breaks = y_breaks, labels = y_labels, expand = c(0, 0)) +
      labs(title = NULL, x = x_lab, y = NULL) +
      theme_pries() +
      theme(
        plot.title   = element_text(size = 7.5, face = "bold", hjust = 0.5, margin = margin(b = 1.8)),
        axis.line.y  = if (show_y) element_line(colour = PAL$ink, linewidth = 0.28) else element_blank(),
        axis.ticks.y = if (show_y) element_line(colour = PAL$ink, linewidth = 0.26) else element_blank(),
        axis.text.y  = if (show_y) element_text(size = 6.7, colour = PAL$ink) else element_blank(),
        plot.margin  = margin(1.8, 2.0, 1.8, if (show_y) 1.5 else 1.0, unit = "mm")
      )

    if (!is.null(ann_df) && nrow(ann_df) > 0) {
      p <- p + geom_text(
        data = ann_df, aes(x = x, y = y, label = lbl, hjust = hjust),
        inherit.aes = FALSE, size = 2.05, colour = PAL$ink, family = "Arial",
        fontface = ann_df$face
      )
    }
    if (!is.null(extra_ann)) p <- p + extra_ann
    p
  }

  d1 <- df[df$contrast == "YAB-Y0", , drop = FALSE]
  ann1 <- data.frame(
    y = c(10.6, 9.6, 8.0, 3.0),
    x = c(
      d1$display_lo95[d1$method == "Zero change"] - 0.0020,
      d1$display_hi95[d1$method == "Fixed reference"] + 0.0020,
      d1$display_hi95[d1$method == "PRIES"] + 0.0020,
      d1$display_hi95[d1$method == "Independent (NN)"] + 0.0020
    ),
    lbl = sprintf("%.4f", c(
      d1$display_estimate[d1$method == "Zero change"],
      d1$display_estimate[d1$method == "Fixed reference"],
      d1$display_estimate[d1$method == "PRIES"],
      d1$display_estimate[d1$method == "Independent (NN)"]
    )),
    hjust = c(1, 0, 0, 0),
    face  = c("plain", "plain", "bold", "plain"),
    stringsAsFactors = FALSE
  )
  extra1 <- annotate("text", x = 0.071, y = 5.5,
                     label = fmt_minus(sprintf("-%.1f%%", rel_drop)),
                     hjust = 1, vjust = 0.5, size = 2.35, colour = PAL$pries_dk,
                     fontface = "bold", family = "Arial")

  p1 <- make_col(d1, "Combined", "Combined MSE", c(0.020, 0.072), c(0.025, 0.045, 0.065),
                 show_y = TRUE, na_rows = "NicheNet v2", ann_df = ann1, extra_ann = NULL)

  d2 <- df[df$contrast == "Combined", , drop = FALSE]
  ann2 <- data.frame(
    y = c(8.0, 5.0, 3.0, 1.0),
    x = c(
      d2$display_lo95[d2$method == "PRIES"] - 2.5,
      d2$display_lo95[d2$method == "LASSO"] - 2.5,
      d2$display_lo95[d2$method == "Independent (NN)"] - 2.5,
      d2$display_estimate[d2$method == "NicheNet v2"] + 3.5
    ),
    lbl = sprintf("%.1f%%", c(
      d2$display_estimate[d2$method == "PRIES"],
      d2$display_estimate[d2$method == "LASSO"],
      d2$display_estimate[d2$method == "Independent (NN)"],
      d2$display_estimate[d2$method == "NicheNet v2"]
    )),
    hjust = c(1, 1, 1, 0),
    face  = c("bold", "plain", "plain", "plain"),
    stringsAsFactors = FALSE
  )
  p2 <- make_col(d2, "Recovery", "Recall@2 (%) \u2191", c(43, 104), c(50, 75, 100),
                 show_y = FALSE, na_rows = c("Zero change", "Fixed reference"), ann_df = ann2)

  d3 <- df[df$contrast == "mean_two", , drop = FALSE]
  ann3 <- data.frame(
    y = c(10.6, 9.6, 8.0, 3.0),
    x = c(
      d3$display_lo95[d3$method == "Zero change"] - 0.0014,
      d3$display_hi95[d3$method == "Fixed reference"] + 0.0014,
      d3$display_hi95[d3$method == "PRIES"] + 0.0014,
      d3$display_hi95[d3$method == "Independent (NN)"] + 0.0014
    ),
    lbl = sprintf("%.5f", c(
      d3$display_estimate[d3$method == "Zero change"],
      d3$display_estimate[d3$method == "Fixed reference"],
      d3$display_estimate[d3$method == "PRIES"],
      d3$display_estimate[d3$method == "Independent (NN)"]
    )),
    hjust = c(1, 0, 0, 0),
    face  = c("plain", "plain", "bold", "plain"),
    stringsAsFactors = FALSE
  )
  p3 <- make_col(d3, "Omission", "Omission MSE", c(0.023, 0.060), c(0.025, 0.040, 0.055),
                 show_y = FALSE, ref_vline = fixed_omit, na_rows = "NicheNet v2", ann_df = ann3)

  list(p1 = p1, p2 = p2, p3 = p3)
}

# --- Panel 3b: Paired Donor Changes (Overview + Open-Axis Zoom) --------------
build_3b <- function() {
  df <- read_panel_tsv(
    "F3bc_link.tsv",
    c("display_id", "delta_YAB-Y0_mse", "delta_mean_two_mse", "recovery_direction")
  )
  df$x <- df[["delta_YAB-Y0_mse"]] * 1000
  df$y <- df[["delta_mean_two_mse"]] * 1000
  df$status <- ifelse(df$recovery_direction == "loss", "Lower Recall@2", "Unchanged")

  y_lim  <- c(-1.50, 1.78)
  zoom_x <- c(-1.20, 0.12)

  st_col   <- c("Unchanged" = PAL$unchanged, "Lower Recall@2" = PAL$loss)
  st_shape <- c("Unchanged" = 16,            "Lower Recall@2" = 18)

  far_lbl <- df[df$display_id %in% c("D11", "D19", "D21"), , drop = FALSE]
  far_lbl$lx <- far_lbl$x + 2.8
  far_lbl$ly <- far_lbl$y + c(0.16, -0.18, 0.18)

  p_full <- ggplot(df, aes(x = x, y = y)) +
    annotate("rect", xmin = zoom_x[1], xmax = zoom_x[2],
             ymin = -1.42, ymax = 1.66, fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_point(aes(colour = status, shape = status, size = status)) +
    annotate("text", x = -47.5, y = 1.75, label = "PRIES \u2212 Independent (NN)",
             hjust = 0, vjust = 1, size = 1.92, fontface = "bold", colour = PAL$mid, family = "Arial") +
    geom_text(data = far_lbl, aes(x = lx, y = ly, label = display_id),
              size = 2.0, colour = PAL$ink, hjust = 0, family = "Arial") +
    scale_colour_manual(values = st_col) +
    scale_shape_manual(values = st_shape) +
    scale_size_manual(values = c("Unchanged" = 2.0, "Lower Recall@2" = 2.6), guide = "none") +
    scale_x_continuous(limits = c(-48, 2.5), breaks = c(-40, -20, 0),
                       labels = function(v) fmt_minus(as.character(v))) +
    scale_y_continuous(limits = y_lim, breaks = c(-1, 0, 1),
                       labels = function(v) fmt_minus(as.character(v))) +
    labs(title = NULL,
         x = expression(Delta*"Combined MSE ("*10^-3*")"),
         y = expression(Delta*"Omission MSE ("*10^-3*")")) +
    theme_pries() +
    theme(
      legend.position        = "inside",
      legend.position.inside = c(0.02, 0.87),
      legend.justification   = c(0, 1),
      legend.text            = element_text(size = 6.0),
      legend.key.height      = unit(2.5, "mm"),
      legend.key.width       = unit(2.6, "mm"),
      plot.margin            = margin(1.2, 1.2, 1.2, 1.6, unit = "mm")
    )

  sub_df  <- df[df$x >= zoom_x[1] & df$x <= zoom_x[2], , drop = FALSE]
  loss_df <- sub_df[sub_df$recovery_direction == "loss", , drop = FALSE]

  lbl_pos <- data.frame(
    display_id = c("D08", "D09", "D10", "D12"),
    lx         = c(-0.30, -0.55, -0.48, -1.065),
    ly         = c(-0.52, 0.78, 1.38, 0.54),
    stringsAsFactors = FALSE
  )
  loss_lbl <- merge(loss_df[, c("display_id", "x", "y")], lbl_pos, by = "display_id")

  p_zoom <- ggplot(sub_df, aes(x = x, y = y)) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_segment(data = loss_lbl, aes(x = x, y = y, xend = lx, yend = ly),
                 colour = PAL$loss, linewidth = 0.28) +
    geom_point(aes(colour = status, shape = status, size = status)) +
    geom_text(data = loss_lbl, aes(x = lx, y = ly, label = display_id),
              size = 2.08, fontface = "bold", colour = PAL$loss_dk,
              vjust = ifelse(loss_lbl$ly > loss_lbl$y, -0.25, 1.18), family = "Arial") +
    scale_colour_manual(values = st_col) +
    scale_shape_manual(values = st_shape) +
    scale_size_manual(values = c("Unchanged" = 2.1, "Lower Recall@2" = 2.75), guide = "none") +
    scale_x_continuous(limits = zoom_x, breaks = c(-1.0, -0.5, 0),
                       labels = c("\u22121.0", "\u22120.5", "0")) +
    scale_y_continuous(limits = y_lim, breaks = c(-1, 0, 1)) +
    labs(title = NULL, x = expression(Delta*"MSE ("*10^-3*", detail)"), y = NULL) +
    theme_pries() +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_line(colour = PAL$rule, linewidth = 0.30),
      plot.title   = element_text(size = 7.4, face = "bold", colour = PAL$mid, hjust = 0.5),
      plot.margin  = margin(1.8, 1.8, 1.8, 0.8, unit = "mm")
    )

  list(full = p_full, zoom = p_zoom)
}

# --- Panel 3c: Per-Donor Signal Rank Tracks (Compact IL-13 + Tall IL-17A) ----
build_3c <- function() {
  df <- read_panel_tsv(
    "F3c_recovery.tsv",
    c("display_id", "method_id", "target", "single_rank", "combined_rank",
      "single_top2", "combined_top2")
  )
  df <- df[df$method_id == "Ridge", , drop = FALSE]
  donors <- sprintf("D%02d", 1:22)
  df$display_id <- factor(df$display_id, levels = donors)

  df$track_cat <- ifelse(
    df$single_top2 == 1 & df$combined_top2 == 0, "Dropped",
    ifelse(df$single_top2 == 0 & df$combined_top2 == 0, "Missed", "Retained")
  )
  df$same_rank <- abs(df$single_rank - df$combined_rank) < 1e-6

  cat_col <- c("Retained" = PAL$il13, "Dropped" = PAL$loss, "Missed" = "#647888")

  d13 <- df[df$target == "IL13", , drop = FALSE]
  p_top <- ggplot(d13, aes(x = display_id)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.3, ymax = 2.5,
             fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 2.5, colour = PAL$muted, linewidth = 0.30, linetype = "dashed") +
    geom_segment(aes(xend = display_id, y = single_rank, yend = combined_rank),
                 colour = PAL$il13, linewidth = 0.50) +
    geom_point(aes(y = single_rank, size = same_rank),
               shape = 21, fill = PAL$white, colour = PAL$il13, stroke = 0.50) +
    geom_point(aes(y = combined_rank, size = !same_rank), shape = 16, colour = PAL$il13) +
    scale_size_manual(values = c("TRUE" = 2.15, "FALSE" = 1.45), guide = "none") +
    scale_y_reverse(limits = c(3.2, 0.35), breaks = c(1, 2)) +
    labs(title = NULL, x = NULL, y = "IL-13") +
    theme_pries() +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x  = element_blank(),
      plot.title   = element_text(size = 7.6, face = "bold"),
      plot.margin  = margin(1.8, 1.8, 0.4, 1.8, unit = "mm")
    )

  d17 <- df[df$target == "IL17A", , drop = FALSE]
  drop_lbl <- d17[d17$combined_top2 == 0, , drop = FALSE]
  drop_lbl$lbl_x <- as.numeric(drop_lbl$display_id)
  drop_lbl$lbl_y <- drop_lbl$combined_rank
  drop_lbl$lbl_x[drop_lbl$display_id == "D04"] <- 2.7;  drop_lbl$lbl_y[drop_lbl$display_id == "D04"] <- 29.8
  drop_lbl$lbl_x[drop_lbl$display_id == "D08"] <- 6.7;  drop_lbl$lbl_y[drop_lbl$display_id == "D08"] <- 29.8
  drop_lbl$lbl_x[drop_lbl$display_id == "D09"] <- 10.6; drop_lbl$lbl_y[drop_lbl$display_id == "D09"] <- 28.0
  drop_lbl$lbl_x[drop_lbl$display_id == "D10"] <- 10.0; drop_lbl$lbl_y[drop_lbl$display_id == "D10"] <- 18.2
  drop_lbl$lbl_x[drop_lbl$display_id == "D12"] <- 12.0; drop_lbl$lbl_y[drop_lbl$display_id == "D12"] <- 7.5

  p_bot <- ggplot(d17, aes(x = display_id)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.2, ymax = 2.5,
             fill = PAL$bg_tint, colour = NA) +
    geom_hline(yintercept = 2.5, colour = PAL$muted, linewidth = 0.30, linetype = "dashed") +
    geom_segment(aes(xend = display_id, y = single_rank, yend = combined_rank, colour = track_cat),
                 linewidth = 0.52) +
    geom_point(aes(y = single_rank, colour = track_cat, size = same_rank),
               shape = 21, fill = PAL$white, stroke = 0.50) +
    geom_point(aes(y = combined_rank, colour = track_cat, shape = track_cat, size = !same_rank)) +
    geom_text(data = drop_lbl,
              aes(x = lbl_x, y = lbl_y, label = as.character(display_id), colour = track_cat),
              size = 1.98, fontface = "bold", family = "Arial", inherit.aes = FALSE) +
    scale_colour_manual(values = cat_col) +
    scale_shape_manual(values = c("Retained" = 16, "Dropped" = 18, "Missed" = 17)) +
    scale_size_manual(values = c("TRUE" = 2.15, "FALSE" = 1.55), guide = "none") +
    scale_y_reverse(limits = c(32.0, 0.2), breaks = c(1, 10, 20, 30)) +
    labs(title = NULL, x = "Held-out donor", y = "IL-17A rank") +
    theme_pries() +
    theme(
      axis.text.x = element_text(size = 6.1, angle = 55, hjust = 1, vjust = 1),
      plot.title  = element_text(size = 7.2, face = "bold", colour = PAL$mid, margin = margin(b = 1.2)),
      plot.margin = margin(0.6, 1.8, 1.8, 1.8, unit = "mm")
    )

  p_bot <- p_bot +
    annotate("point", x = c(15.5,15.5), y = c(20,25), shape=c(21,16), colour=PAL$ink,size=1.85) +
    annotate("text", x = c(16.2,16.2), y = c(20,25),label=c("Single","Combined"),hjust=0, size=2.15, family="Arial", colour=PAL$ink)
  (p_top / p_bot) + plot_layout(heights = c(0.33, 1.0))
}

# --- Panel 3d: Hero Raincloud + Paired Slope Plot (IL-13 vs IL-17A) ----------
build_3d <- function() {
  geo <- read_panel_tsv("F3d_e_geometry.tsv", c("display_id", "IL13_cosine", "IL17A_cosine"))
  prd <- read_panel_tsv("F3d_e_paired.tsv",
                         c("metric", "mean_IL13", "mean_IL17A", "mean_difference",
                           "lo95", "hi95", "positive", "n"))
  mns <- read_panel_tsv("F3d_e_means.tsv", c("signal", "metric", "mean", "lo95", "hi95"))

  cos_p <- prd[prd$metric == "cosine", , drop = FALSE]
  cos_m <- mns[mns$metric == "cosine", , drop = FALSE]

  # Flanking half-violins (paired donor measurements)
  hv_13 <- half_violin_df(geo$IL13_cosine,  x0 = 0.96, side = -1, max_w = 0.28)
  hv_17 <- half_violin_df(geo$IL17A_cosine, x0 = 2.04, side =  1, max_w = 0.28)

  mean_df <- data.frame(
    x_pt  = c(0.88, 2.12),
    mean  = c(cos_m$mean[cos_m$signal == "IL13"], cos_m$mean[cos_m$signal == "IL17A"]),
    lo95  = c(cos_m$lo95[cos_m$signal == "IL13"], cos_m$lo95[cos_m$signal == "IL17A"]),
    hi95  = c(cos_m$hi95[cos_m$signal == "IL13"], cos_m$hi95[cos_m$signal == "IL17A"]),
    col   = c(PAL$il13_dk, PAL$il17_dk),
    stringsAsFactors = FALSE
  )

  delta_lbl <- fmt_minus(sprintf(
    "\u0394 = +%.3f [%.3f, %.3f]  (%d/%d)",
    cos_p$mean_difference, cos_p$lo95, cos_p$hi95, cos_p$positive, cos_p$n
  ))

  ggplot(geo) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_polygon(data = hv_13, aes(x = x, y = y), fill = PAL$il13_lt, alpha = 0.72, colour = NA) +
    geom_polygon(data = hv_17, aes(x = x, y = y), fill = PAL$il17_lt, alpha = 0.78, colour = NA) +
    geom_segment(aes(x = 1, xend = 2, y = IL13_cosine, yend = IL17A_cosine),
                 colour = "#8EA2B2", alpha = 0.52, linewidth = 0.44) +
    geom_point(aes(x = 1, y = IL13_cosine),  shape = 16, colour = PAL$il13, size = 1.8) +
    geom_point(aes(x = 2, y = IL17A_cosine), shape = 17, colour = PAL$il17, size = 1.8) +
    geom_segment(data = mean_df, aes(x = x_pt, xend = x_pt, y = lo95, yend = hi95),
                 colour = PAL$ink, linewidth = 0.85, lineend = "round") +
    geom_point(data = mean_df, aes(x = x_pt, y = mean),
               shape = 21, fill = PAL$white, colour = PAL$ink, size = 2.6, stroke = 0.65) +
    annotate("text", x = 0.65, y = mean_df$mean[1], label = sprintf("%.3f", mean_df$mean[1]),
             hjust = 1, vjust = 0.5, size = 2.25, fontface = "bold", colour = PAL$il13_dk, family = "Arial") +
    annotate("text", x = 2.35, y = 0.13, label = sprintf("%.3f", mean_df$mean[2]),
             hjust = 0, vjust = 0.5, size = 2.25, fontface = "bold", colour = PAL$il17_dk, family = "Arial") +
    annotate("text", x = 1.5, y = 0.85, label = delta_lbl,
             hjust = 0.5, vjust = 0.5, size = 2.2, fontface = "bold", colour = PAL$ink, family = "Arial") +
    # Compact 4-condition experimental schematic (single vs co-stimulation increment)
    annotate("segment", x = 0.63, xend = 0.90, y = -0.10, yend = -0.10,
             colour = PAL$il13_dk, linewidth = 0.45,
             arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    annotate("segment", x = 0.65, xend = 0.90, y = -0.34, yend = -0.34,
             colour = PAL$il13_dk, linewidth = 0.45,
             arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    annotate("segment", x = 0.53, xend = 0.53, y = -0.15, yend = -0.29,
             colour = PAL$il17_dk, linewidth = 0.45,
             arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    annotate("segment", x = 1.00, xend = 1.00, y = -0.15, yend = -0.29,
             colour = PAL$il17_dk, linewidth = 0.45,
             arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    annotate("text", x = c(0.53, 1.00, 0.53, 1.00), y = c(-0.10, -0.10, -0.34, -0.34),
             label = c("Veh", "IL-13", "IL-17A", "Both"),
             size = 1.78, fontface = "bold", colour = PAL$ink, family = "Arial") +
    scale_x_continuous(limits = c(0.39, 2.62), breaks = c(1, 2), labels = c("IL-13", "IL-17A")) +
    scale_y_continuous(limits = c(-0.42, 0.90), breaks = c(-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 1))) +
    labs(title = NULL, x = NULL, y = "Cosine similarity") +
    theme_pries() +
    theme(
      axis.text.x = element_text(size = 7.3, face = "bold", colour = PAL$ink),
      plot.margin = margin(1.8, 2.2, 1.8, 1.8, unit = "mm")
    )
}

# --- Panel 3e: Per-Treatment Response MSE Across All 3 Arms (Real Data!) -----
build_3e <- function() {
  df <- read_panel_tsv("S2_arms.tsv", c("arm", "method", "mean_mse", "lo_mse", "hi_mse"))
  keep <- c("Ridge", "Joint_OLS", "Full_PICN", "Indep_Q_sum", "Indep_OLS")
  m_lbl <- c("Ridge" = "PRIES", "Joint_OLS" = "Joint OLS", "Full_PICN" = "NNLS+L2",
             "Indep_Q_sum" = "Independent (NN)", "Indep_OLS" = "Independent")
  df <- df[df$method %in% keep & df$arm %in% c("Combined","IL13","IL17"), , drop = FALSE]
  stopifnot(nrow(df)==15)
  df$display <- factor(unname(m_lbl[df$method]), levels = unname(m_lbl[keep]))
  arm_lbl <- c("Combined" = "Combined", "IL17" = "IL-17A", "IL13" = "IL-13")
  df$arm_f <- factor(unname(arm_lbl[df$arm]), levels = c("IL-13", "IL-17A", "Combined"))

  # Vertical dodge offsets within each treatment arm
  offsets <- setNames(c(-0.24, -0.12, 0.0, 0.12, 0.24), unname(m_lbl[keep]))
  df$y <- as.numeric(df$arm_f) + unname(offsets[as.character(df$display)])

  ggplot(df, aes(x = mean_mse, y = y, colour = display, shape = display)) +
    geom_segment(aes(x = lo_mse, xend = hi_mse, y = y, yend = y), linewidth = 0.55, lineend = "round") +
    geom_point(size = 2.05) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(0.018, 0.122), breaks = c(0.02, 0.05, 0.08, 0.11)) +
    scale_y_continuous(limits = c(0.55, 3.45), breaks = 1:3, labels = c("IL-13", "IL-17A", "Combined"),
                       expand = c(0, 0)) +
    labs(title = NULL, x = "Held-out MSE", y = NULL) +
    theme_pries() +
    theme(
      legend.position        = "inside",
      legend.position.inside = c(0.99, 0.98),
      legend.justification   = c(1, 1),
      legend.text            = element_text(size = 5.8),
      legend.key.width       = unit(2.8, "mm"),
      legend.key.height      = unit(2.8, "mm"),
      legend.spacing.y       = unit(0.4, "mm"),
      plot.margin            = margin(1.8, 2.2, 1.8, 1.8, unit = "mm")
    ) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
}

# --- Panel 3f: Observed Contrast Magnitude (SCOP Violins + Raw Dots) ---------
build_3f <- function() {
  geo <- read_panel_tsv(
    "F3d_e_geometry.tsv",
    c("display_id", "IL13_single_rms", "IL17A_single_rms", "combined_rms", "h_rms")
  )
  mns <- read_panel_tsv("F3d_e_means.tsv", c("signal", "metric", "median"))

  rms_long <- rbind(
    data.frame(grp = "IL-13",      val = geo$IL13_single_rms),
    data.frame(grp = "IL-17A",     val = geo$IL17A_single_rms),
    data.frame(grp = "Combined",   val = geo$combined_rms),
    data.frame(grp = "Non-add. h", val = geo$h_rms)
  )
  grp_levels <- c("IL-13", "IL-17A", "Combined", "Non-add. h")
  rms_long$grp <- factor(rms_long$grp, levels = grp_levels)
  rms_long$x_pt <- as.numeric(rms_long$grp) + ave(rms_long$val, rms_long$grp, FUN = function(v) det_offset(v, 0.14))

  v_fill <- c("IL-13" = PAL$il13_lt, "IL-17A" = PAL$il17_lt,
              "Combined" = PAL$pries_lt, "Non-add. h" = PAL$loss_lt)
  p_col  <- c("IL-13" = PAL$il13, "IL-17A" = PAL$il17,
              "Combined" = PAL$pries, "Non-add. h" = PAL$loss)

  med_df <- data.frame(
    x   = 1:4,
    med = c(
      mns$median[mns$signal == "IL13"  & mns$metric == "single_rms"],
      mns$median[mns$signal == "IL17A" & mns$metric == "single_rms"],
      mns$median[mns$signal == "both"  & mns$metric == "combined_rms"],
      mns$median[mns$signal == "both"  & mns$metric == "h_rms"]
    ),
    col = c(PAL$il13_dk, PAL$il17_dk, PAL$pries_dk, PAL$loss_dk)
  )

  ggplot(rms_long, aes(x = grp, y = val, fill = grp)) +
    geom_violin(colour = NA, width = 0.78, alpha = 0.85, trim = TRUE) +
    geom_point(aes(x = x_pt, colour = grp), shape = 16, size = 1.45, alpha = 0.82) +
    geom_point(data = med_df, aes(x = x, y = med), shape = 23, fill = PAL$white,
               colour = PAL$ink, size = 2.35, stroke = 0.60, inherit.aes = FALSE) +
    geom_text(data = med_df, aes(x = x, y = 0.435, label = sprintf("%.3f", med)),
              size = 2.05, fontface = "bold", colour = med_df$col, family = "Arial",
              inherit.aes = FALSE) +
    scale_fill_manual(values = v_fill) +
    scale_colour_manual(values = p_col) +
    scale_y_continuous(limits = c(0, 0.46), breaks = c(0, 0.1, 0.2, 0.3, 0.4)) +
    scale_x_discrete(labels=c("IL-13","IL-17A","Both","h")) +
    labs(title = NULL, x = NULL, y = expression("Response RMS ("*log[2]*")")) +
    theme_pries() +
    theme(plot.margin = margin(1.8, 2.2, 1.8, 1.8, unit = "mm"))
}
