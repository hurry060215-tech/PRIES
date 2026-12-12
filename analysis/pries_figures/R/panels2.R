source("style.R")
source("drawing.R")
ta_lig  <- tab(file.path(B_DIR, "loso_taskA_by_ligand.tsv"))
ta_u    <- tab(file.path(B_DIR, "loso_taskA_units.tsv"))
sol_s   <- tab(file.path(B_DIR, "loso_solvers_summary.tsv"))
sol_lig <- tab(file.path(B_DIR, "loso_solvers_by_ligand.tsv"))
sol_u   <- tab(file.path(B_DIR, "loso_solvers_units.tsv"))
ctx_cl  <- tab(file.path(B_DIR, "loso_context_cluster_ci.tsv"))
cl_aud  <- tab(file.path(B_DIR, "loso_cluster_and_observed_audit.tsv"))
scal    <- tab(file.path(B_DIR, "scalability_benchmark.tsv"))
paired  <- tab(file.path(B_DIR, "ismb_final_paired_stats.tsv"))

m_map <- c(
  Ridge           = "PRIES",
  Joint_OLS       = "OLS",
  Full_NNLS_Ridge = "NNLS+L2",
  LASSO           = "LASSO",
  ElasticNet      = "Elastic Net",
  NicheNet_v2     = "NicheNet v2",
  Independent     = "Independent"
)
f2_cols <- c(
  "PRIES"        = c_picn,
  "OLS"         = f2_navy,
  "NNLS+L2"     = f2_mint,
  "LASSO"       = f2_lav,
  "Elastic Net" = f2_peach,
  "NicheNet v2" = g_md,
  "Independent" = g_lt
)

# --- Panel a: 23-cytokine transfer lollipop ---
ta_lig <- ta_lig[order(ta_lig$delta_vs_wrong, decreasing = TRUE), ]
ta_lig$lab <- paste0(ta_lig$ligand, " (", ta_lig$n_studies, ")")
ta_lig$lab <- factor(ta_lig$lab, levels = ta_lig$lab)

p_a <- ggplot(ta_lig, aes(y = lab)) +
  geom_vline(xintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = delta_vs_wrong, yend = lab), colour = g_pale, linewidth = 0.50) +
  geom_errorbar(aes(xmin = lo_wrong, xmax = hi_wrong), orientation = "y", width = 0.24, colour = mid, linewidth = 0.28) +
  geom_point(aes(x = delta_vs_wrong, fill = median_r_fixed), shape = 21, size = 1.65, colour = ink, stroke = 0.24) +
  scale_fill_gradientn(colours = pal_f2_sq, limits = range(ta_lig$median_r_fixed), name = "Med. r",
                       guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(2, "mm"), barwidth = unit(20, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  labs(title = "Transfer across 23 cytokines", x = expression(Delta * "MSE vs wrong ligand"), y = NULL) +
  theme_nature(base_size = 7.8) +
  theme(axis.text.y=element_text(size=7),legend.position="bottom",legend.direction="horizontal")

# --- Panel b: Win rate vs negative controls ---
cl_g <- cl_aud[cl_aud$section == "TaskA_global", ]
cl_g$comp_f <- factor(cl_g$comparison, levels = c("vs Shuffled genes", "vs Wrong ligand", "vs Zero baseline"),
                      labels = c("vs Shuffled", "vs Wrong", "vs Zero"))

p_b <- ggplot(cl_g, aes(x = comp_f, y = win_unit * 100, fill = comp_f)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_col(width = 0.54, colour = NA) +
  geom_text(aes(label = sprintf("%.1f%%", win_unit * 100)),
            vjust = -0.35, size = 2.52, family = "Arial", fontface = "bold", colour = ink) +
  scale_fill_manual(values = c("vs Shuffled" = c_picn, "vs Wrong" = f2_mint, "vs Zero" = f2_peach)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 108)) +
  labs(title = "Win rate vs controls", x = NULL, y = "Units with lower MSE (%)") +
  theme_nature(base_size = 7.8)

# --- Panel c: Optional 50:50 Shrinkage ---
ctx_sub <- ctx_cl[ctx_cl$stratum != "All", ]
ctx_sub$bin <- factor(ctx_sub$stratum, levels = c("n_same=1", "n_same=2-3", "n_same>=4"),
                      labels = c("1\n(81)", "2\u20133\n(56)", "\u22654\n(57)"))
ref_map <- c(Shrinkage_50_50 = "50:50 shrink", Same_cell_Q = "Cell-matched", Pooled_Q = "Pooled", Different_cell_Q = "Cross-cell")
ctx_sub$ref <- factor(ref_map[ctx_sub$reference], levels = c("50:50 shrink", "Pooled", "Cross-cell", "Cell-matched"))

p_c <- ggplot(ctx_sub, aes(x = bin, y = delta_vs_pooled, colour = ref)) +
  geom_hline(yintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_pointrange(aes(ymin = lo_pool_cl, ymax = hi_pool_cl, size = ifelse(ref == "50:50 shrink", 0.42, 0.32)),
                  position = position_dodge(width = 0.56), linewidth = 0.45) +
  scale_size_identity() +
  annotate("text", x = 1.79, y = -0.037, label = "*", size = 3.2, fontface = "bold", colour = c_picn_d) +
  annotate("text", x = 2.79, y = -0.026, label = "*", size = 3.2, fontface = "bold", colour = c_picn_d) +
  scale_colour_manual(values = c("50:50 shrink" = c_picn, "Cell-matched" = f2_red, "Pooled" = g_dk, "Cross-cell" = f2_peach), name = NULL) +
  coord_cartesian(ylim = c(-0.046, 0.228)) +
  labs(title = "Optional 50:50 shrinkage", x = "Same-cell studies (185 total)", y = expression(Delta * "MSE vs Pooled")) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.71, 0.80))

# --- Panel d: Borderless Square-Tile 7-Method Scorecard ---
sol_s$label <- factor(m_map[sol_s$method],
                      levels = rev(c("PRIES", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "NicheNet v2", "Independent")))
mets <- list(
  list(col = "top1",     lbl = "Top-1", inv = FALSE, fmt = function(x) sprintf("%.1f%%", x * 100)),
  list(col = "top3",     lbl = "Top-3", inv = FALSE, fmt = function(x) sprintf("%.1f%%", x * 100)),
  list(col = "mrr",      lbl = "MRR",   inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "auroc",    lbl = "AUC",   inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "mean_mse", lbl = "MSE",   inv = TRUE,  fmt = function(x) sprintf("%.4f", x)),
  list(col = "median_r", lbl = "r",     inv = FALSE, fmt = function(x) sprintf("%.2f", x))
)
score_df <- do.call(rbind, lapply(mets, function(mt) {
  v <- sol_s[[mt$col]]; fin <- is.finite(v)
  vv <- if (mt$inv) -v else v
  rng <- range(vv[fin])
  nm <- if (diff(rng) > 1e-12) (vv - rng[1]) / diff(rng) else rep(0.5, length(v))
  data.frame(label = sol_s$label, metric = mt$lbl, norm = ifelse(fin, nm, NA_real_),
             txt = ifelse(fin, mt$fmt(v), "\u2014"), stringsAsFactors = FALSE)
}))
score_df$metric <- factor(score_df$metric, levels = c("Top-1", "Top-3", "MRR", "AUC", "MSE", "r"))
p_d <- plot_nature_scorecard(score_df, pal_f2_sq, "23-ligand scorecard", hero_label = "PRIES", hero_col = c_picn_d)

# --- Panel e: Top-1 vs MSE ---
sol_p <- sol_s[!is.na(sol_s$mean_mse), ]
lbl_off <- list(
  "PRIES"        = c(0.011,  1.5),
  "NNLS+L2"     = c(0.012,  0.7),
  "LASSO"       = c(0.014, -0.5),
  "OLS"         = c(0.012, -2.5),
  "Elastic Net" = c(0.014, -4.4),
  "Independent" = c(-0.010, 2.2)
)
sol_p$lx <- mapply(function(m, x) x + lbl_off[[as.character(m)]][1], sol_p$label, sol_p$mean_mse)
sol_p$ly <- mapply(function(m, y) y * 100 + lbl_off[[as.character(m)]][2], sol_p$label, sol_p$top1)
sol_p$hj <- ifelse(sol_p$label == "Independent", 1, 0)

p_e <- ggplot(sol_p, aes(x = mean_mse, y = top1 * 100, fill = label)) +
  geom_hline(yintercept = sol_s$top1[sol_s$method == "NicheNet_v2"] * 100,
             colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  annotate("text", x = 0.335, y = 46.8, label = "NicheNet v2", hjust = 1, size = 2.55, family = "Arial", colour = mid) +
  geom_point(aes(size = ifelse(label == "PRIES", 3.1, 2.1)), shape = 21, colour = ink, stroke = 0.30) + scale_size_identity() +
  geom_text(aes(x = lx, y = ly, label = label, hjust = hj, fontface = ifelse(label == "PRIES", "bold", "plain")),
            colour = ink, size = 2.55, family = "Arial") +
  scale_fill_manual(values = f2_cols) +
  coord_cartesian(xlim = c(0.128, 0.340), ylim = c(45.5, 65.5)) +
  labs(title = "Top-1 vs response MSE", x = "Held-out MSE", y = "Top-1 (%)") +
  theme_nature(base_size = 7.8)

# --- Panel f: 1:1 Square PRIES vs NicheNet v2 ---
sl_sub <- sol_lig[sol_lig$method %in% c("Ridge", "NicheNet_v2"), ]
sl_w <- reshape(sl_sub[, c("ligand", "method", "top1")], idvar = "ligand", timevar = "method", direction = "wide")
sl_w$win <- ifelse(sl_w$top1.Ridge > sl_w$top1.NicheNet_v2, "PRIES",
            ifelse(sl_w$top1.Ridge == sl_w$top1.NicheNet_v2, "Tie", "NicheNet"))
hi_ligs <- sl_w[sl_w$ligand %in% c("IL4", "IFNG", "TNFA", "IFNB", "IGF1"), ]

p_f <- ggplot(sl_w, aes(x = top1.NicheNet_v2 * 100, y = top1.Ridge * 100, fill = win)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_point(shape = 21, size = 2.0, colour = ink, stroke = 0.28) +

  scale_fill_manual(values = c("PRIES" = c_picn, "Tie" = f2_mint, "NicheNet" = g_lt)) +
  coord_fixed(ratio = 1, xlim = c(-3, 103), ylim = c(-3, 103)) +
  labs(title = "PRIES vs NicheNet v2", x = "NicheNet v2 Top-1 (%)", y = "PRIES Top-1 (%)") +
  theme_nature(base_size = 7.8)

# --- Row 3: g Violin r (N=736) + h Cumulative Top-K + i Bubble Landscape ---
r_deconv <- sol_u[sol_u$method == "Ridge", "r_eval"]
v736 <- rbind(
  data.frame(stage = "Wrong\nligand",  r = ta_u$r_wrong),
  data.frame(stage = "Fixed\nreference",    r = ta_u$r_fixed),
  data.frame(stage = "Conditional\nfit",  r = r_deconv)
)
v736$stage <- factor(v736$stage, levels = c("Wrong\nligand", "Fixed\nreference", "Conditional\nfit"))
v736_med <- aggregate(r ~ stage, v736, median)

p_g <- ggplot(v736, aes(x = stage, y = r, fill = stage)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(width = 0.72, colour = NA, alpha = 0.55, trim = TRUE) +
  stat_summary(fun = median, geom = "point", shape = 21, size = 1.9, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = v736_med, aes(y = 1.03, label = sprintf("%.2f", r)), size = 2.45, family = "Arial", fontface = "bold", colour = ink) +
  scale_fill_manual(values = c("Wrong\nligand" = g_md, "Fixed\nreference" = f2_mint, "Conditional\nfit" = c_picn)) +
  coord_cartesian(ylim = c(-0.39, 1.13)) +
  labs(title = "Correlation dist. (N = 736)", x = NULL, y = "Held-out Pearson r") +
  theme_nature(base_size = 7.8)

ks <- 1:10
top_methods <- c("Ridge", "Joint_OLS", "Full_NNLS_Ridge", "LASSO", "NicheNet_v2", "Independent")
rk_df <- do.call(rbind, lapply(top_methods, function(mt) {
  sub <- sol_u[sol_u$method == mt, ]
  data.frame(method = unname(m_map[mt]), K = ks, recall = sapply(ks, function(k) mean(sub$rank_true <= k) * 100), stringsAsFactors = FALSE)
}))
rk_df$method <- factor(rk_df$method, levels = c("PRIES", "OLS", "NNLS+L2", "LASSO", "NicheNet v2", "Independent"))

p_h <- ggplot(rk_df, aes(x = K, y = recall, colour = method)) +
  geom_line(aes(linewidth = ifelse(method == "PRIES", 0.92, 0.52))) +
  scale_linewidth_identity() +
  geom_point(size = 1.15) +
  scale_colour_manual(values = f2_cols, name = NULL) +
  scale_x_continuous(breaks = c(1, 3, 5, 8, 10)) +
  coord_cartesian(ylim = c(44, 98)) +
  labs(title = "Cumulative Top-K recall", x = "Rank threshold (K)", y = "Recovery (%)") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.74, 0.34))

bub <- sol_lig[sol_lig$method == "Ridge", ]
if (!"n_studies" %in% names(bub)) bub$n_studies <- ta_lig$n_studies[match(bub$ligand, ta_lig$ligand)]
hi_b <- bub[bub$ligand %in% c("TGFB1", "IFNG", "IL4", "IFNB", "IFNA", "FGF2"), ]
hi_b$ly <- hi_b$top1 * 100 + c(FGF2 = 10, IFNA = -13.0, IFNB = -12.5, IFNG = 11.5, IL4 = 12.6, TGFB1 = -13.0)[hi_b$ligand]
hi_b$lx <- hi_b$n_studies * c(FGF2 = 1.08, IFNA = 1.05, IFNB = 0.88, IFNG = 0.87, IL4 = 0.96, TGFB1 = 0.91)[hi_b$ligand]

p_i <- ggplot(bub, aes(x = n_studies, y = top1 * 100, size = pmax(median_r, 0.1), fill = pmin(mean_mse, 0.45))) +
  geom_point(shape = 21, colour = ink, stroke = 0.26, alpha = 0.88) +
  geom_text(data = hi_b, aes(x = lx, y = ly, label = ligand), size = 2.15, family = "Arial", colour = ink, show.legend = FALSE) +
  scale_size_continuous(range = c(1.6, 4.4), guide = "none") +
  scale_fill_gradientn(colours = c("#E8F8FB", "#94DCEB", "#F3B69E", "#E66B5B"), limits = c(0, 0.45), name = "MSE",
                       guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(9, "mm"), barwidth = unit(1.8, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  scale_x_log10(breaks = c(10, 20, 50, 100)) +
  coord_cartesian(ylim = c(-4, 104)) +
  labs(title = "Cytokine landscape (size = r)", x = "Studies (log10)", y = "PRIES Top-1 (%)") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.84, 0.28))

# --- Row 4 Panel j: ENLARGED Direct Paired Top-1 CIs + concise title ---
pj_df <- paired[paired$comparison %in% c("LOSO Top-1: PICN - OLS", "LOSO Top-1: PICN - NNLS+L2",
                                         "LOSO Top-1: PICN - NicheNet v2", "LOSO Top-1: PICN - Independent"), ]
lbl_j <- c(
  "LOSO Top-1: PICN - OLS"         = "PRIES \u2212 OLS",
  "LOSO Top-1: PICN - NNLS+L2"     = "PRIES \u2212 NNLS+L2",
  "LOSO Top-1: PICN - NicheNet v2" = "PRIES \u2212 NicheNet v2",
  "LOSO Top-1: PICN - Independent" = "PRIES \u2212 Independent"
)
pj_df$lbl <- factor(lbl_j[pj_df$comparison],
                    levels = rev(c("PRIES \u2212 Independent", "PRIES \u2212 NicheNet v2", "PRIES \u2212 OLS", "PRIES \u2212 NNLS+L2")))
pj_df$sig <- pj_df$ci_lo > 0

p_j <- ggplot(pj_df, aes(x = mean * 100, y = lbl, colour = sig)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.42) +
  geom_errorbar(aes(xmin = ci_lo * 100, xmax = ci_hi * 100), orientation = "y", width = 0.24, linewidth = 0.72) +
  geom_point(size = 2.6) +
  geom_text(aes(x = ci_hi * 100 + 0.7, label = sprintf("%+.1f pp [%+.1f, %+.1f]", mean * 100, ci_lo * 100, ci_hi * 100)),
            hjust = 0, size = 2.40, family = "Arial", fontface = "bold", colour = ink) +
  scale_colour_manual(values = c("TRUE" = c_picn_d, "FALSE" = g_dk)) +
  coord_cartesian(xlim = c(-2.0, 30.5)) +
  labs(title = "Paired Top-1 gain (599-study 95% CI)", x = expression(Delta * "Top-1 (percentage points)"), y = NULL) +
  theme_nature(base_size = 7.8)

# --- Row 4 Panel k: 20-Query Batch Runtime ---
sc400 <- scal[scal$sweep == "sweep_K" & scal$K == 400, ]
rt_map <- c(Ridge = "PRIES (solve)", Joint_OLS = "OLS (SVD)", Full_NNLS_Ridge = "NNLS+L2",
            LASSO = "LASSO", ElasticNet = "Elastic Net", Independent = "Independent")
sc400$label <- rt_map[sc400$method]
sc400 <- sc400[order(sc400$runtime_ms, decreasing = TRUE), ]
sc400$lab_f <- factor(sc400$label, levels = sc400$label)
sc400$is_h  <- sc400$method == "Ridge"

p_k <- ggplot(sc400, aes(x = runtime_ms, y = lab_f, fill = is_h)) +
  geom_col(width = 0.62, colour = NA) +
  geom_text(aes(x = runtime_ms + 10, label = sprintf("%.0f ms", runtime_ms),
                fontface = ifelse(is_h, "bold", "plain")),
            hjust = 0, size = 2.30, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("TRUE" = c_picn, "FALSE" = g_lt)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 465)) +
  labs(title = expression("20-query runtime (" * N[cand] * " = 400)"), x = "Wall-clock time (ms)", y = NULL) +
  theme_nature(base_size = 7.8)
