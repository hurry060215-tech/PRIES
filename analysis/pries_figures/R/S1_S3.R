source("style.R")
width_mm <- 184

m_map <- c(Ridge = "PRIES", Joint_OLS = "OLS", Full_NNLS_Ridge = "NNLS+L2",
           LASSO = "LASSO", ElasticNet = "Elastic Net", NicheNet_v2 = "NicheNet v2", Independent = "Independent")
s1_cols <- c("PRIES" = c_picn, "OLS" = f2_navy, "NNLS+L2" = f2_mint,
             "LASSO" = f2_lav, "Elastic Net" = f2_peach, "Independent" = g_md)

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Masked-4,038 Audit, Win-Rate Invariance & Scaling Curves
# ==============================================================================
cl_aud <- tab(file.path(B_DIR, "loso_cluster_and_observed_audit.tsv"))
scal   <- tab(file.path(B_DIR, "scalability_benchmark.tsv"))

s1_a <- cl_aud[cl_aud$section %in% c("TaskA_global", "TaskA_observed_fixed4038"), ]
s1_a$mode_lbl <- ifelse(s1_a$mode == "global_4038_genes", "Fixed 4,038 (zero-fill)", "Masked 4,038 (no fill)")
s1_a$comp_f <- factor(s1_a$comparison, levels = c("vs Zero baseline", "vs Wrong ligand", "vs Shuffled genes"))

p_s1a <- ggplot(s1_a, aes(x = comp_f, y = unit_mean, colour = mode_lbl)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_pointrange(aes(ymin = unit_lo, ymax = unit_hi), position = position_dodge(width = 0.42),
                  size = 0.46, linewidth = 0.56) +
  scale_colour_manual(values = c("Fixed 4,038 (zero-fill)" = c_picn, "Masked 4,038 (no fill)" = f2_red), name = NULL) +
  labs(title = "Single-factor masked-4,038 audit (599-study CI)", x = NULL, y = expression(Delta * "MSE (95% cluster CI)")) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.73, 0.84))

s1_b <- rbind(
  data.frame(comp = s1_a$comparison[s1_a$mode == "global_4038_genes"], wt = "736 units (4,038)",      win = s1_a$win_unit[s1_a$mode == "global_4038_genes"] * 100),
  data.frame(comp = s1_a$comparison[s1_a$mode == "global_4038_genes"], wt = "599 studies (equal wt)", win = s1_a$win_study[s1_a$mode == "global_4038_genes"] * 100),
  data.frame(comp = s1_a$comparison[s1_a$mode == "masked_4038_genes"], wt = "Masked 4,038 (599 st.)", win = s1_a$win_study[s1_a$mode == "masked_4038_genes"] * 100)
)
s1_b$comp <- factor(s1_b$comp, levels = c("vs Zero baseline", "vs Wrong ligand", "vs Shuffled genes"))
p_s1b <- ggplot(s1_b, aes(x = comp, y = win, fill = wt)) +
  geom_col(position = position_dodge(width = 0.72, preserve = "single"), width = 0.60, colour = NA) +
  geom_text(aes(label = sprintf("%.1f", win)), position = position_dodge(width = 0.72),
            vjust = -0.35, size = 2.26, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(c_picn, f2_mint, f2_peach), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 115)) +
  labs(title = "Sensitivity to weighting & missingness", x = NULL, y = "Win rate (%)") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.32, 0.88))

sc_k <- scal[scal$sweep == "sweep_K", ]; sc_k$label <- factor(m_map[sc_k$method], levels = names(s1_cols))
sc_g <- scal[scal$sweep == "sweep_G", ]; sc_g$label <- factor(m_map[sc_g$method], levels = names(s1_cols))

p_s1c <- ggplot(sc_k, aes(x = K, y = runtime_ms, colour = label, fill = label)) +
  geom_line(aes(linewidth = ifelse(label == "PRIES", 0.92, 0.55))) + scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  scale_colour_manual(values = s1_cols, name = NULL) + scale_fill_manual(values = s1_cols, name = NULL) +
  labs(title = "Candidate count · 5,000 genes", x = "Candidate pool size (K)", y = "Wall-clock time (ms)") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.78, 0.28))

p_s1d <- ggplot(sc_g, aes(x = G / 1000, y = runtime_ms, colour = label, fill = label)) +
  geom_line(aes(linewidth = ifelse(label == "PRIES", 0.92, 0.55))) + scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_y_log10(breaks = c(0.3, 1, 3, 10, 30, 100)) +
  scale_colour_manual(values = s1_cols, name = NULL) + scale_fill_manual(values = s1_cols, name = NULL) +
  labs(title = "Gene count · 30 candidates", x = "Number of genes (\u00d71,000)", y = "Wall-clock time (ms)") +
  theme_nature(base_size = 7.8)

savefig_supp(1, 156, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)
  plotat(2.5,  3.5, 88.5, 73.0, p_s1a)
  plotat(93.0, 3.5, 89.0, 73.0, p_s1b)
  plotat(2.5,  80.0, 88.5, 73.0, p_s1c)
  plotat(93.0, 80.0, 89.0, 73.0, p_s1d)
  plab(1.5, 2.2, "a"); plab(92.0, 2.2, "b")
  plab(1.5, 78.8, "c"); plab(92.0, 78.8, "d")
})

# ==============================================================================
# SUPPLEMENTARY FIGURE S2: Collinearity Simulation + Per-Arm Recall@K & NON-TRUNCATED AUROC
# ==============================================================================
sim  <- tab(file.path(B_DIR, "collinearity_simulation.tsv"))
op_s <- tab(file.path(B_DIR, "openpool30_extended_summary.tsv"))
sim_agg <- aggregate(cbind(resp_mse, coef_rmse) ~ cosine + method, sim, mean)
sim_map <- c("PICN-Ridge" = "PRIES", "PICN-OLS" = "OLS", "PICN-NNLS" = "NNLS+L2", "Independent" = "Independent")
sim_agg$method <- factor(sim_map[sim_agg$method], levels = c("PRIES", "OLS", "NNLS+L2", "Independent"))
scols <- c("PRIES" = c_picn, "OLS" = f3_peri, "NNLS+L2" = f3_aqua, "Independent" = g_dk)

p_s2a <- ggplot(sim_agg, aes(x = cosine, y = resp_mse, colour = method, fill = method)) +
  geom_line(linewidth = 0.78) + geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_colour_manual(values = scols, name = NULL) + scale_fill_manual(values = scols, name = NULL) +
  labs(title = "Held-out response MSE vs collinearity", x = "Active-pair cosine similarity", y = "Response MSE") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.24, 0.78))

p_s2b <- ggplot(sim_agg, aes(x = cosine, y = coef_rmse, colour = method, fill = method)) +
  geom_line(linewidth = 0.78) + geom_point(shape = 21, size = 1.9, colour = ink, stroke = 0.25) +
  scale_colour_manual(values = scols, name = NULL) + scale_fill_manual(values = scols, name = NULL) +
  labs(title = "Individual coefficient RMSE vs collinearity", x = "Active-pair cosine similarity", y = "Coefficient RMSE") +
  theme_nature(base_size = 7.8)

m3_map <- c(Ridge = "PRIES", Joint_OLS = "OLS", Full_PICN = "NNLS+L2",
            Indep_Q_sum = "Indep. (NN)", Indep_OLS = "Independent", NicheNet_v2 = "NicheNet v2")
arm_df <- op_s[op_s$arm %in% c("IL13", "IL17", "Combined") & op_s$method %in% names(m3_map), ]
arm_df$label <- factor(m3_map[arm_df$method], levels = c("PRIES", "OLS", "NNLS+L2", "Indep. (NN)", "Independent", "NicheNet v2"))
arm_df$arm_f <- factor(arm_df$arm, levels = c("IL13", "IL17", "Combined"), labels = c("IL-13", "IL-17A", "Combined"))
arm_cols <- c("PRIES" = c_picn, "OLS" = f3_peri, "NNLS+L2" = f3_aqua, "Indep. (NN)" = f3_rose,
              "Independent" = g_md, "NicheNet v2" = f3_gold)

p_s2c <- ggplot(arm_df, aes(x = arm_f, y = recall_at_k * 100, fill = label)) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA) +
  scale_fill_manual(values = arm_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 120)) +
  labs(title = "GSE146374 30-candidate Recall@K by arm", x = NULL, y = "Recall@K (%)") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.50, 0.92), legend.direction = "horizontal") +
  guides(fill = guide_legend(nrow = 2))

p_s2d <- ggplot(arm_df, aes(x = arm_f, y = auroc, fill = label)) +
  geom_hline(yintercept = 0.5, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA) +
  scale_fill_manual(values = arm_cols, name = NULL) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 1.08)) +
  labs(title = "GSE146374 30-candidate AUROC by arm", x = NULL, y = "AUROC") +
  theme_nature(base_size = 7.8)

savefig_supp(2, 156, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)
  plotat(2.5,  3.5, 88.5, 73.0, p_s2a)
  plotat(93.0, 3.5, 89.0, 73.0, p_s2b)
  plotat(2.5,  80.0, 88.5, 73.0, p_s2c)
  plotat(93.0, 80.0, 89.0, 73.0, p_s2d)
  plab(1.5, 2.2, "a"); plab(92.0, 2.2, "b")
  plab(1.5, 78.8, "c"); plab(92.0, 78.8, "d")
})

# ==============================================================================
# SUPPLEMENTARY FIGURE S3: TRANSPOSED HORIZONTAL 23-Cytokine Atlas
# ==============================================================================
sol_lig <- tab(file.path(B_DIR, "loso_solvers_by_ligand.tsv"))
sol_lig$m_lbl <- factor(m_map[sol_lig$method],
                        levels = rev(c("PRIES", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "NicheNet v2", "Independent")))
ord_l <- sol_lig[sol_lig$method == "Ridge", ]; ord_l <- ord_l[order(ord_l$top1, decreasing = TRUE), ]
sol_lig$lig_f <- factor(sol_lig$ligand, levels = ord_l$ligand)

p_s3a <- ggplot(sol_lig, aes(x = lig_f, y = m_lbl, fill = top1 * 100)) +
  geom_tile(width = 0.90, height = 0.90, colour = white, linewidth = 0.55) +
  geom_text(aes(label = sprintf("%.0f", top1 * 100)), colour = ink, size = 2.36, family = "Arial") +
  scale_fill_gradientn(colours = pal_f2_sq, limits = c(0, 100), breaks = c(0, 50, 100), name = "Top-1 %",
                       guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(22, "mm"), barwidth = unit(2.1, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  coord_fixed(ratio = 1) +
  labs(title = "Top-1 ligand recovery (%) across 23 cytokines", x = NULL, y = NULL) +
  theme_nature(base_size = 7.8) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 7.1, angle = 40, hjust = 1, colour = ink),
        axis.text.y = element_text(size = 7.1, colour = ink),
        legend.position = "right")

sol_m <- sol_lig[sol_lig$method != "NicheNet_v2", ]
sol_m$m_lbl <- factor(sol_m$m_lbl, levels = rev(c("PRIES", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "Independent")))

p_s3b <- ggplot(sol_m, aes(x = lig_f, y = m_lbl, fill = pmin(mean_mse, 0.50))) +
  geom_tile(width = 0.90, height = 0.90, colour = white, linewidth = 0.55) +
  geom_text(aes(label = sprintf("%.2f", mean_mse)), colour = ink, size = 2.14, family = "Arial") +
  scale_fill_gradientn(colours = pal_seq_clay, limits = c(0, 0.50), breaks = c(0, 0.25, 0.50), name = "MSE",
                       guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(20, "mm"), barwidth = unit(2.1, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  coord_fixed(ratio = 1) +
  labs(title = "Held-out evaluation response MSE across 23 cytokines", x = NULL, y = NULL) +
  theme_nature(base_size = 7.8) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 7.1, angle = 40, hjust = 1, colour = ink),
        axis.text.y = element_text(size = 7.1, colour = ink),
        legend.position = "right")

savefig_supp(3, 126, function() {
  rect_g(0, 0, width_mm, H, fill = white, stroke = NA)
  plotat(2.5, 3.5,  179.0, 62.0, p_s3a)
  plotat(2.5, 67.5, 179.0, 56.0, p_s3b)
  plab(1.5, 2.2, "a")
  plab(1.5, 66.2, "b")
})
