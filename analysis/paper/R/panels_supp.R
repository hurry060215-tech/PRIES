# ==============================================================================
# panels_supp.R
# Supplementary Figures S1-S5 (178 mm print width), matching the exact bright
# SCOP-inspired palette and clean open-axis style of Main Figures 1-4.
# ==============================================================================

# --- Figure S1: Missingness/Weighting Sensitivity + Compute Resources --------
build_figS1 <- function() {
  ms <- read_panel_tsv("S1_missingness.tsv",
                        c("section", "comparison", "unit_mean", "unit_lo", "unit_hi",
                          "study_mean", "study_lo", "study_hi"))
  ms <- ms[ms$section %in% c("TaskA_global", "TaskA_observed_fixed4038"), , drop = FALSE]
  ms$sec_lbl <- ifelse(ms$section == "TaskA_global", "Zero-filled", "Observed-only")
  ms$comp_lbl <- gsub("^vs ", "", ms$comparison)
  ms$y <- as.numeric(factor(ms$comp_lbl, levels = c("Zero baseline", "Wrong ligand", "Shuffled genes"))) +
    ifelse(ms$sec_lbl == "Zero-filled", 0.14, -0.14)

  p_a <- ggplot(ms, aes(y = y, colour = sec_lbl, shape = sec_lbl)) +
    geom_vline(xintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_segment(aes(x = unit_lo, xend = unit_hi, y = y, yend = y), linewidth = 0.60, lineend = "round") +
    geom_point(aes(x = unit_mean), size = 2.3) +
    scale_colour_manual(values = c("Zero-filled" = PAL$pries, "Observed-only" = PAL$nnls)) +
    scale_shape_manual(values = c("Zero-filled" = 16, "Observed-only" = 18)) +
    scale_x_continuous(limits = c(-0.082, 0.005), breaks = c(-0.08, -0.04, 0),
                       labels = function(v) fmt_minus(formatC(v, format = "f", digits = 2))) +
    scale_y_continuous(limits = c(0.5, 3.5), breaks = 1:3,
                       labels = c("vs Zero", "vs Wrong", "vs Shuffled"), expand = c(0, 0)) +
    labs(title = NULL, x = "\u0394MSE (unit-weighted) \u2193", y = NULL, tag = "a") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.2), legend.margin = margin(t = -1.5))

  res <- read_panel_tsv("S1_resources.tsv", c("sweep", "G", "K", "method", "runtime_ms", "peak_mb"))
  m_map <- c("Ridge" = "PRIES", "Joint_OLS" = "Joint OLS", "Full_NNLS_Ridge" = "NNLS+L2", "Independent" = "Independent")
  res <- res[res$method %in% names(m_map), , drop = FALSE]
  res$display <- factor(unname(m_map[res$method]), levels = unname(m_map))

  r_k <- res[res$sweep == "sweep_K", , drop = FALSE]
  p_b <- ggplot(r_k, aes(x = K, y = runtime_ms, colour = display, shape = display)) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 2.0) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    scale_y_log10() +
    labs(title = NULL, x = "Candidates (K)", y = "Runtime (ms / 20 queries)", tag = "b") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.0), legend.margin = margin(t = -1.5))

  r_g <- res[res$sweep == "sweep_G", , drop = FALSE]
  p_c <- ggplot(r_g, aes(x = G / 1000, y = peak_mb, colour = display, shape = display)) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 2.0) +
    scale_colour_manual(values = method_col) +
    scale_shape_manual(values = method_shape) +
    labs(title = NULL, x = expression("Genes ("*10^3*")"), y = "Peak memory (MB)", tag = "c") +
    theme_pries() +
    theme(legend.position = "none")

  bc <- (p_b | p_c) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.text = element_text(size = 6.0), legend.margin = margin(t = -1.5))

  (p_a | bc) + plot_layout(widths = c(1.0, 2.15))
}

# --- Figure S2: Simulation + Omission Error Axes + ASMC Projection Decomp ----
build_figS2 <- function() {
  sim <- read_panel_tsv("F3f_means.tsv", c("cosine", "display", "response_mse", "coefficient_rmse", "sum_error"))
  sim$display <- factor(sim$display, levels = c("Independent", "PRIES", "NNLS+L2", "Joint OLS"))

  p_a <- ggplot(sim, aes(x = cosine, y = sum_error, colour = display, shape = display)) +
    geom_line(linewidth = 0.65) + geom_point(size = 1.9) +
    scale_colour_manual(values = method_col) + scale_shape_manual(values = method_shape) +
    labs(title = NULL, x = "Cosine overlap", y = "Weight-sum error \u2193", tag = "a") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.2), legend.margin = margin(t = -1.5))

  p_b <- ggplot(sim, aes(x = cosine, y = response_mse, colour = display, shape = display)) +
    geom_line(linewidth = 0.65) + geom_point(size = 1.9) +
    scale_colour_manual(values = method_col) + scale_shape_manual(values = method_shape) +
    labs(title = NULL, x = "Cosine overlap", y = "Response MSE \u2193", tag = "b") +
    theme_pries() +
    theme(legend.position = "none")

  ax <- read_panel_tsv("S2_omission_error_axes.tsv", c("part", "zero", "fixed", "gain"))
  ax$part_f <- factor(ifelse(ax$part == "mean", "Half-sum\n(mean)", "Half-diff.\n(contrast)"),
                      levels = c("Half-sum\n(mean)", "Half-diff.\n(contrast)"))
  ax$x_pt <- as.numeric(ax$part_f) + ave(ax$gain, ax$part_f, FUN = function(v) det_offset(v, 0.14))
  meds <- aggregate(gain ~ part_f, ax, mean)
  meds$x <- as.numeric(meds$part_f)

  p_c <- ggplot(ax, aes(x = part_f, y = gain, fill = part_f)) +
    geom_hline(yintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_violin(colour = NA, width = 0.72, alpha = 0.80, trim = TRUE) +
    geom_point(aes(x = x_pt, colour = part_f), shape = 16, size = 1.6, alpha = 0.85) +
    geom_point(data = meds, aes(x = x, y = gain), shape = 23, fill = PAL$white,
               colour = PAL$ink, size = 2.4, stroke = 0.6, inherit.aes = FALSE) +
    scale_fill_manual(values = c("Half-sum\n(mean)" = PAL$pries_lt, "Half-diff.\n(contrast)" = PAL$nnls_lt)) +
    scale_colour_manual(values = c("Half-sum\n(mean)" = PAL$pries, "Half-diff.\n(contrast)" = PAL$nnls)) +
    labs(title = NULL, x = NULL, y = "MSE gain vs zero \u2191", tag = "c") +
    theme_pries()

  pr <- read_panel_tsv("F2g_projection.tsv", c("dataset", "method_id", "method", "total_mse", "outside_mse", "within_mse"))
  asmc <- pr[pr$dataset == "ASMC" & pr$method_id %in% c("Indep_OLS", "Indep_Q_sum", "Joint_OLS", "Ridge"), , drop = FALSE]
  ord <- c("Independent", "Independent (NN)", "Joint OLS", "PRIES")
  asmc <- asmc[match(ord, asmc$method), , drop = FALSE]
  asmc$method <- factor(asmc$method, levels = rev(ord))
  st <- rbind(
    data.frame(method = asmc$method, comp = "Outside-ref.", xmin = 0, xmax = asmc$outside_mse),
    data.frame(method = asmc$method, comp = "Within-ref.",  xmin = asmc$outside_mse, xmax = asmc$total_mse)
  )
  st$y <- as.numeric(st$method)

  p_d <- ggplot(st) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.28, ymax = y + 0.28, fill = comp), colour = NA) +
    geom_vline(xintercept = asmc$outside_mse[1], colour = PAL$ink, linewidth = 0.32, linetype = "dashed") +
    geom_text(data = asmc, aes(x = total_mse + 0.0012, y = as.numeric(method), label = sprintf("%.4f", total_mse)),
              hjust = 0, size = 2.0, colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = c("Outside-ref." = PAL$outside, "Within-ref." = PAL$within)) +
    scale_x_continuous(limits = c(0, 0.068), breaks = c(0, 0.02, 0.04, 0.06), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 4.55), breaks = 1:4, labels = levels(asmc$method), expand = c(0, 0)) +
    labs(title = NULL, x = "Total MSE \u2193", y = NULL, tag = "d") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.0), legend.margin = margin(t = -1.5))

  p_e <- ggplot(sim,aes(cosine,coefficient_rmse,colour=display,shape=display)) +
    geom_line(linewidth=.60)+geom_point(size=1.9)+scale_y_log10()+
    scale_colour_manual(values=method_col)+scale_shape_manual(values=method_shape)+
    labs(x="Cosine overlap",y="Coefficient RMSE (log)",tag="e")+theme_pries()+
    theme(legend.position="none")
  ab <- (p_a | p_b) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.text = element_text(size = 6.2), legend.margin = margin(t = -1.5))
  (ab / (p_c | p_d) / (p_e | build_s2f())) + plot_layout(heights = c(1.06, 1.0, 0.96))
}

# --- Figure S3: Per-Cytokine Performance Across 23 Cytokines -----------------
build_figS3 <- function() {
  df <- read_panel_tsv("S3_cytokines.tsv", c("ligand", "method", "n_studies", "mean_mse", "top1"))
  m_map <- c("Ridge" = "PRIES", "Joint_OLS" = "Joint OLS", "Full_NNLS_Ridge" = "NNLS+L2",
             "CytoSig-z" = "CytoSig (z)", "NicheNet_v2" = "NicheNet v2")
  sub <- df[df$method %in% names(m_map), , drop = FALSE]
  sub$display <- factor(unname(m_map[sub$method]), levels = unname(m_map))

  ord_lig <- sub$ligand[sub$display == "PRIES"][order(sub$top1[sub$display == "PRIES"])]
  sub$lig_f <- factor(sub$ligand, levels = ord_lig)

  n_lig <- length(ord_lig)
  bands <- data.frame(ymin = seq(1, n_lig, by = 2) - 0.5, ymax = seq(1, n_lig, by = 2) + 0.5)

  p_a <- ggplot(sub, aes(x = top1 * 100, y = lig_f, colour = display, shape = display)) +
    geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = "#F5F9FC", colour = NA) +
    geom_point(size = 1.95, alpha = 0.92, position = position_dodge(width = 0.58, orientation = "y")) +
    scale_colour_manual(values = method_col) + scale_shape_manual(values = method_shape) +
    scale_x_continuous(limits = c(0, 102), breaks = c(0, 25, 50, 75, 100)) +
    labs(title = NULL, x = "Top-1 (%) \u2191", y = NULL, tag = "a") +
    theme_pries() +
    theme(legend.position = "top", legend.text = element_text(size = 6.4), axis.text.y = element_text(size = 6.7))

  sub_mse <- sub[is.finite(sub$mean_mse), , drop = FALSE]
  p_b <- ggplot(sub_mse, aes(x = mean_mse, y = lig_f, colour = display, shape = display)) +
    geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = "#F5F9FC", colour = NA) +
    geom_point(size = 1.95, alpha = 0.92, position = position_dodge(width = 0.58, orientation = "y")) +
    scale_colour_manual(values = method_col) + scale_shape_manual(values = method_shape) +
    labs(title = NULL, x = "Held-out MSE \u2193", y = NULL, tag = "b") +
    theme_pries() +
    theme(legend.position = "top", legend.text = element_text(size = 6.2), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.title = element_text(margin = margin(l = 8, b = 3)))

  (p_a | p_b) + plot_layout(widths = c(1.15, 1.0))
}

# --- Figure S4: Top-K Curves, Context Strata, CV & Native Catalog Ranks ------
build_figS4 <- function() {
  tk <- read_panel_tsv("S4_topK.tsv", c("method", "k", "credit"))
  m_map <- c("Ridge" = "PRIES", "Joint_OLS" = "Joint OLS", "Full_NNLS_Ridge" = "NNLS+L2",
             "NicheNet_v2" = "NicheNet v2", "Independent" = "Independent")
  tk <- tk[tk$method %in% names(m_map), , drop = FALSE]
  tk$display <- factor(unname(m_map[tk$method]), levels = unname(m_map))

  p_a <- ggplot(tk, aes(x = k, y = credit * 100, colour = display, shape = display)) +
    geom_line(linewidth = 0.62) + geom_point(size = 1.65) +
    scale_colour_manual(values = method_col) + scale_shape_manual(values = method_shape) +
    scale_x_continuous(breaks = c(1, 3, 5, 10)) +
    labs(title = NULL, x = "K", y = "Recall@K (%) \u2191", tag = "a") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 5.8), legend.margin = margin(t = -1.5))

  cx <- read_panel_tsv("S4_context.tsv", c("stratum", "reference", "delta_vs_pooled", "lo_pool_cl", "hi_pool_cl"))
  cx <- cx[cx$reference %in% c("Same_cell_Q", "Shrinkage_50_50"), , drop = FALSE]
  cx$ref_lbl <- ifelse(cx$reference == "Same_cell_Q", "Matched only", "50:50 shrinkage")
  cx$y <- as.numeric(factor(cx$stratum, levels = rev(unique(cx$stratum)))) +
    ifelse(cx$ref_lbl == "Matched only", 0.14, -0.14)

  p_b <- ggplot(cx, aes(y = y, colour = ref_lbl, shape = ref_lbl)) +
    geom_vline(xintercept = 0, colour = PAL$rule, linewidth = 0.35, linetype = "dashed") +
    geom_segment(aes(x = lo_pool_cl, xend = hi_pool_cl, y = y, yend = y), linewidth = 0.60, lineend = "round") +
    geom_point(aes(x = delta_vs_pooled), size = 2.1) +
    scale_colour_manual(values = c("Matched only" = PAL$indep_nn, "50:50 shrinkage" = PAL$pries)) +
    scale_shape_manual(values = c("Matched only" = 17, "50:50 shrinkage" = 16)) +
    scale_y_continuous(breaks = seq_along(unique(cx$stratum)), labels=c("4+","2–3","1","All")) +
    labs(title = NULL, x = "\u0394MSE vs pooled \u2193", y = "Matched studies", tag = "b") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.0), legend.margin = margin(t = -1.5))

  cv <- read_panel_tsv("S4_CV.tsv", c("scheme", "mse"))
  cv$scheme_f <- factor(cv$scheme, levels = c("pooled", "matched", "half"),
                        labels = c("Pooled", "Matched", "50:50"))
  stopifnot(!anyNA(cv$scheme_f), all(table(cv$point_id,cv$scheme_f)==1),length(unique(cv$point_id))==45)
  cv$x_pt <- as.numeric(cv$scheme_f) + ave(cv$mse, cv$scheme_f, FUN = function(v) det_offset(v, 0.12))

  cv_m <- aggregate(mse ~ scheme_f, cv, mean)
  cv_m$x0 <- as.numeric(cv_m$scheme_f)
  p_c <- ggplot(cv, aes(x = as.numeric(scheme_f), y = mse, group = scheme_f, fill = scheme_f)) +
    geom_violin(colour = NA, width = 0.56, alpha = 0.62, trim = TRUE) +
    geom_line(aes(x = x_pt, group = point_id), color = "#C4D4DF", linewidth = 0.22, alpha = 0.55) +
    geom_point(aes(x = x_pt, colour = scheme_f), shape = 16, size = 1.35, alpha = 0.85) +
    geom_point(data = cv_m, aes(x = x0, y = mse), inherit.aes = FALSE,
               shape = 23, fill = PAL$white, colour = PAL$ink, size = 2.3, stroke = 0.55) +
    scale_fill_manual(values = c("Pooled" = PAL$pries_lt, "Matched" = PAL$indep_nn_lt, "50:50" = PAL$nnls_lt)) +
    scale_colour_manual(values = c("Pooled" = PAL$pries, "Matched" = PAL$indep_nn, "50:50" = PAL$nnls)) +
    scale_x_continuous(breaks = 1:3, labels = c("Pooled", "Matched", "50:50")) +
    labs(title = NULL, x = NULL, y = "CV MSE \u2193", tag = "c") +
    theme_pries()

  nr <- read_panel_tsv("S4_native_ranks.tsv", c("dataset", "target", "method", "rank", "n_candidates"))
  nr$task <- paste(nr$dataset, nr$target)
  nr$task <- gsub("GSE46903_IL4_increment IL4", "GSE46903: IL-4 incr.", nr$task, fixed=TRUE)
  nr$task <- gsub("GSE46903_paired_IL4 IL4", "GSE46903: paired IL-4", nr$task, fixed=TRUE)
  nr$m_lbl <- gsub("_native$", "", nr$method)
  nr$m_lbl <- gsub("_v2", " v2", nr$m_lbl)

  p_d <- ggplot(nr, aes(x = rank, y = m_lbl, colour = m_lbl)) +
    geom_point(shape = 16, size = 1.7, alpha = 0.72, position = position_jitter(height = 0.18, width = 0, seed=20261217)) +
    facet_wrap(~task, scales = "fixed", ncol = 2) +
    scale_x_log10(limits=c(0.8,1450),breaks=c(1,10,100,1000)) +
    scale_colour_manual(values = c("PRIES" = PAL$pries, "CytoSig" = PAL$cytosig,
                                   "NicheNet v2" = PAL$nnls, "Lignature" = PAL$lasso)) +
    labs(title = NULL, x = "Target rank (log scale) \u2193", y = NULL, tag = "d") +
    theme_pries() +
    theme(strip.text = element_text(size = 6.2, face = "bold"), axis.text.y = element_text(size = 6.0))

  ((p_a | p_b) / (p_c | p_d) / build_s4e()) + plot_layout(heights = c(0.94, 1.25, 0.86))
}

# --- Figure S5: ST2 Fold Agreement + Glial Absolute MSE + 30-Cand Registry ---
build_figS5 <- function() {
  fp <- read_panel_tsv("F4b_state_profiles.tsv", c("cell", "fold", "pearson_r"))
  fp$cell <- factor(fp$cell, levels = c("BMMC", "BMB"))
  fp$x_pt <- as.numeric(fp$cell) + c(-0.10, 0, 0.10)[fp$fold]
  m_fp <- aggregate(pearson_r ~ cell, fp, mean)
  m_fp$x <- as.numeric(m_fp$cell)

  p_a <- ggplot(fp, aes(x = x_pt, y = pearson_r, colour = cell)) +
    geom_point(shape = 16, size = 2.4) +
    geom_segment(data = m_fp, aes(x = x - 0.24, xend = x + 0.24, y = pearson_r, yend = pearson_r),
                 colour = PAL$ink, linewidth = 0.72, inherit.aes = FALSE) +
    geom_text(data = m_fp, aes(x = x, y = 0.93, label = sprintf("%.2f", pearson_r)),
              size = 2.15, fontface = "bold", colour = PAL$ink, family = "Arial", inherit.aes = FALSE) +
    scale_colour_manual(values = c("BMMC" = PAL$pries_dk, "BMB" = PAL$nnls_dk)) +
    scale_x_continuous(limits = c(0.45, 2.55), breaks = 1:2, labels = c("BMMC", "BMB")) +
    scale_y_continuous(limits = c(0.35, 0.98), breaks = c(0.4, 0.6, 0.8), expand = c(0, 0)) +
    labs(title = NULL, x = NULL, y = "Pearson r \u2191", tag = "a") +
    theme_pries()

  arm <- read_panel_tsv("F4f_arms.tsv", c("arm", "mean_zero", "mean_OLS", "mean_fixed"))
  arm_lbl <- c("CD11b" = "Areg\u2192AS", "GFAP" = "Egfr\u2192AS", "IL33" = "Il33\u2192MG", "ST2" = "ST2\u2192MG")
  arm$arm_f <- factor(unname(arm_lbl[arm$arm]), levels = rev(unname(arm_lbl)))
  long <- rbind(
    data.frame(arm_f = arm$arm_f, m = "Zero",               mse = arm$mean_zero),
    data.frame(arm_f = arm$arm_f, m = "Single-profile OLS", mse = arm$mean_OLS),
    data.frame(arm_f = arm$arm_f, m = "Fixed negative Q",   mse = arm$mean_fixed)
  )

  p_b <- ggplot(long, aes(x = mse, y = arm_f, colour = m, shape = m)) +
    geom_hline(yintercept = 1:4, colour = PAL$rule, linewidth = 0.30) +
    geom_point(size = 2.4, position = position_dodge(width = .46, orientation = "y")) +
    scale_colour_manual(values = c("Zero" = PAL$indep, "Single-profile OLS" = PAL$pries, "Fixed negative Q" = PAL$loss)) +
    scale_shape_manual(values = c("Zero" = 15, "Single-profile OLS" = 16, "Fixed negative Q" = 18)) +
    scale_x_log10() +
    labs(title = NULL, x = "Mean MSE (log scale) \u2193", y = NULL, tag = "b") +
    theme_pries() +
    theme(legend.position = "bottom", legend.text = element_text(size = 5.9), legend.margin = margin(t = -1.5))

  src <- read_panel_tsv("S5_sources.tsv", c("source_class", "candidate"))
  cnt <- as.data.frame(table(src$source_class))
  names(cnt) <- c("cls", "n")
  cnt$lbl <- ifelse(cnt$cls == "matched", "ASMC measured (forced)", "Scaled NicheNet prior")
  cnt$y <- seq_len(nrow(cnt))

  p_c <- ggplot(cnt, aes(y = y)) +
    geom_rect(aes(xmin = 0, xmax = n, ymin = y - 0.28, ymax = y + 0.28, fill = lbl), colour = NA) +
    geom_text(aes(x = n + 1.0, y = y, label = sprintf("%d / 30", n)),
              hjust = 0, size = 2.15, fontface = "bold", colour = PAL$ink, family = "Arial") +
    scale_fill_manual(values = c("ASMC measured (forced)" = PAL$pries, "Scaled NicheNet prior" = PAL$ols)) +
    scale_x_continuous(limits = c(0, 42), breaks = c(0, 10, 20, 30), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, 2.6), breaks = cnt$y, labels = cnt$lbl, expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = NULL, x = "Candidates", y = NULL, tag = "c") +
    theme_pries() +
    theme(plot.margin = margin(2.0, 4.5, 2.0, 2.0, unit = "mm"))

  (p_a | p_b | p_c) + plot_layout(widths = c(0.85, 1.25, 1.0))
}
