source("style.R")
source("drawing.R")
st      <- evidence("f4_st2.tsv")
st_enr  <- tab(file.path(B_DIR, "st2_enriched.tsv"))
st_sc   <- tab(file.path(B_DIR, "st2_gene_scatter.tsv"))
geom    <- evidence("f4_geometry.tsv")
sim     <- tab(file.path(B_DIR, "collinearity_simulation.tsv"))
gl_full <- tab(file.path(B_DIR, "glia_taskA_vs_taskB_summary.tsv"))
ext     <- evidence("f4_external.tsv")

# --- Panel a: Known Binary ST2 Receptor-State Gate ---
methods <- c("Common Q1", "State gate", "Estimated QR")
st$cell_f <- factor(ifelse(st$series == "GSE96695", "BMMC (GSE96695)", "BMB (GSE96694)"),
                    levels = c("BMMC (GSE96695)", "BMB (GSE96694)"))
st$x0 <- match(st$method, methods)
st$x  <- st$x0 + unit_offset(st$fold, 0.11)
agg_a <- aggregate(MSE ~ cell_f + method + x0, st, mean)
ann_a <- data.frame(
  cell_f = factor(c("BMMC (GSE96695)", "BMB (GSE96694)"), levels = c("BMMC (GSE96695)", "BMB (GSE96694)")),
  y_brk  = c(0.300, 0.165), y_l1 = c(0.288, 0.153), y_l2 = c(0.288, 0.153),
  lbl = sprintf("%.1f%%",100*(agg_a$MSE[agg_a$method=="State gate"]/agg_a$MSE[agg_a$method=="Common Q1"]-1))
)

p_a <- ggplot(st, aes(x = x, y = MSE)) +
  geom_col(data = agg_a, aes(x = x0, y = MSE, fill = method), inherit.aes = FALSE, width = 0.52, colour = NA) +
  geom_line(aes(group = fold), colour = g_dk, linewidth = 0.28, alpha = 0.72) +
  geom_point(aes(fill = method), shape = 21, colour = ink, size = 1.5, stroke = 0.26) +
  geom_segment(data = ann_a, aes(x = 1, xend = 2, y = y_brk, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.36) +
  geom_segment(data = ann_a, aes(x = 1, xend = 1, y = y_l1, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.32) +
  geom_segment(data = ann_a, aes(x = 2, xend = 2, y = y_l2, yend = y_brk), inherit.aes = FALSE, colour = ink, linewidth = 0.32) +
  geom_text(data = ann_a, aes(x = 1.5, y = y_brk + 0.024, label = lbl),
            inherit.aes = FALSE, colour = c_picn_d, size = 2.54, fontface = "bold", family = "Arial") +
  facet_wrap(~ cell_f, nrow = 1) +
  scale_fill_manual(values = c("Common Q1" = g_lt, "State gate" = c_picn, "Estimated QR" = f4_gold)) +
  scale_x_continuous(breaks = 1:3, labels = c("Common", "Gate", "QR"), limits = c(0.45, 3.55)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 0.355)) +
  labs(title = "Known binary ST2 KO gate", x = NULL, y = "WT \u2212 KO MSE") +
  theme_nature(base_size = 7.8)

# --- Panel b: KO-arm MSE & WT-KO sign ---
st_ko <- rbind(
  data.frame(cell = st_enr$cell, fold = st_enr$fold, mode = "Common Q1", mse = st_enr$mse_ko_ungated),
  data.frame(cell = st_enr$cell, fold = st_enr$fold, mode = "Estimated Q0",   mse = st_enr$mse_ko_gated)
)
st_ko$cell <- factor(st_ko$cell, levels = c("BMMC", "BMB"))
st_ko$mode <- factor(st_ko$mode, levels = c("Common Q1", "Estimated Q0"))
st_ko_m <- aggregate(mse ~ cell + mode, st_ko, mean)

st_ann <- aggregate(cbind(pearson_r, sign_top20, mse_ko_ungated, mse_ko_gated) ~ cell, st_enr, mean)
st_ann$cell <- factor(st_ann$cell, levels = c("BMMC", "BMB"))
st_ann <- st_ann[order(st_ann$cell), ]
st_ann$drop_pct <- 100 * (st_ann$mse_ko_gated - st_ann$mse_ko_ungated) / st_ann$mse_ko_ungated
st_ann$lbl <- sprintf("KO %.1f%%\nWT\u2212KO sign: %.1f%%", st_ann$drop_pct, st_ann$sign_top20 * 100)
st_ann$x_pos <- c(1.22, 2.02); st_ann$y_pos <- c(0.112, 0.198)

p_b <- ggplot(st_ko, aes(x = cell, y = mse, fill = mode)) +
  geom_col(data = st_ko_m, position = position_dodge(width = 0.64, preserve = "single"), width = 0.52, colour = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             shape = 21, size = 1.45, colour = ink, stroke = 0.26) +
  geom_text(data = st_ann, aes(x = x_pos, y = y_pos, label = lbl),
            inherit.aes = FALSE, size = 2.4, family = "Arial", fontface = "bold", colour = c_picn_d, lineheight = 0.94) +
  scale_fill_manual(values = c("Common Q1" = g_lt, "Estimated Q0" = c_picn), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 0.360)) +
  labs(title = "KO-arm MSE & WT\u2212KO sign", x = NULL, y = "KO-arm MSE") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.72, 0.89))

# --- Panel c: Fold-1 ST2 2D Density Scatter ---
set.seed(42)
sc_sub <- st_sc
sc_sub$cell <- factor(sc_sub$cell, levels = c("BMMC", "BMB"))

p_c <- ggplot(sc_sub, aes(x = predicted, y = observed, colour = cell)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_point(size = 0.46, alpha = 0.29, stroke = 0) +
  stat_density_2d(bins = 5, linewidth = 0.28, alpha = 0.72) +

  annotate("text", x = -2.95, y = 5.80, label = sprintf("BMMC: r = %.2f",unique(st_sc$r[st_sc$cell=="BMMC"])), hjust = 0, size = 2.55, family = "Arial", fontface = "bold", colour = c_picn_d) +
  annotate("text", x = -2.95, y = 4.45, label = sprintf("BMB: r = %.2f",unique(st_sc$r[st_sc$cell=="BMB"])),  hjust = 0, size = 2.55, family = "Arial", fontface = "bold", colour = "#C8523A") +
  scale_colour_manual(values = c("BMMC" = c_picn, "BMB" = f4_warn)) +
  coord_cartesian(xlim = c(-3.1, 4.8), ylim = c(-3.6, 6.4)) +
  labs(title = "Held-out WT\u2212KO (Fold 1)",
       x = expression("Predicted " * Delta * log[2] * "FC"),
       y = expression("Observed " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 7.8)

# --- Panel e: Continuous Collinearity Simulation ---
sim_agg <- aggregate(sum_err ~ cosine + method, sim, mean)
sim_map <- c("PICN-Ridge" = "PRIES", "PICN-OLS" = "OLS", "PICN-NNLS" = "NNLS+L2", "Independent" = "Independent")
sim_agg$method <- factor(sim_map[sim_agg$method], levels = c("PRIES", "OLS", "NNLS+L2", "Independent"))
scols <- c("PRIES" = c_picn, "OLS" = f4_emr, "NNLS+L2" = f4_gold, "Independent" = f4_warn)

p_e <- ggplot(sim_agg, aes(x = cosine, y = sum_err, colour = method, fill = method)) +
  geom_line(aes(linewidth = ifelse(method %in% c("PRIES", "Independent"), 0.86, 0.52))) +
  scale_linewidth_identity() +
  geom_point(shape = 21, size = 1.75, colour = ink, stroke = 0.24) +
  scale_colour_manual(values = scols, name = NULL) + scale_fill_manual(values = scols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, max(sim_agg$sum_err) * 1.12)) +
  labs(title = "Aggregate sum under collinearity", x = "Active-pair cosine similarity", y = "Aggregate sum error") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.24, 0.78))

# --- Row 3 Panel f: ST2 Calibration Deciles ---
cal_df <- do.call(rbind, lapply(split(st_sc, st_sc$cell), function(g) {
  qs <- quantile(g$predicted, probs = seq(0, 1, length.out = 11))
  g$dec <- cut(g$predicted, breaks = unique(qs), include.lowest = TRUE)
  res <- aggregate(cbind(predicted, observed) ~ dec, g, mean)
  se  <- aggregate(observed ~ dec, g, function(x) 1.96 * sd(x) / sqrt(length(x)))
  res$se <- se$observed
  res$cell <- unique(g$cell)
  res
}))
cal_df$cell <- factor(cal_df$cell, levels = c("BMMC", "BMB"))

p_f <- ggplot(cal_df, aes(x = predicted, y = observed, colour = cell)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_errorbar(aes(ymin = observed - se, ymax = observed + se), width = 0.04, linewidth = 0.38) +
  geom_line(linewidth = 0.70) +
  geom_point(size = 1.7) +
  scale_colour_manual(values = c("BMMC" = c_picn, "BMB" = f4_warn), name = NULL) +
  labs(title = "ST2 calibration deciles", x = expression("Bin mean pred. " * Delta * log[2] * "FC"),
       y = expression("Bin mean obs. " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.24, 0.84))

# --- Row 3 Panel g: Task B (fit_Q) vs Shuffled Q in GSE200457 ---
arm_names <- c(CD11b = "Areg\u2192AS", GFAP = "Egfr\u2192AS", IL33 = "Il33\u2192MG", ST2 = "ST2\u2192MG")
gl_full$arm_lbl <- factor(arm_names[gl_full$arm], levels = unname(arm_names))
gl_long <- rbind(
  data.frame(arm_lbl = gl_full$arm_lbl, gsm = gl_full$gsm, mode = "PRIES",
             pct = 100 * (gl_full$fit_Q - gl_full$zero) / gl_full$zero),
  data.frame(arm_lbl = gl_full$arm_lbl, gsm = gl_full$gsm, mode = "Shuffled Q",
             pct = 100 * (gl_full$shuffled - gl_full$zero) / gl_full$zero)
)
gl_long$mode <- factor(gl_long$mode, levels = c("PRIES", "Shuffled Q"))
agg_g <- aggregate(pct ~ arm_lbl + mode, gl_long, mean)
lbl_g <- agg_g[agg_g$mode == "PRIES", ]

p_g <- ggplot(gl_long, aes(x = arm_lbl, y = pct, fill = mode)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(data = agg_g, position = position_dodge(width = 0.70, preserve = "single"), width = 0.58, colour = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.70),
             shape = 21, size = 1.40, colour = ink, stroke = 0.24) +
  geom_text(data = lbl_g, aes(x = arm_lbl, y = 0.65, label = sprintf("%.2f%%", pct)),
            inherit.aes = FALSE, size = 2.5, colour = c_picn_d, fontface = "bold", family = "Arial") +
  scale_fill_manual(values = c("PRIES" = c_picn, "Shuffled Q" = g_lt), name = NULL) +
  coord_cartesian(ylim = c(-4.4, 1.25)) +
  labs(title = "Task B (fit_Q): glial cKO (GSE200457)", x = NULL, y = expression(Delta * "MSE vs Zero (%)")) +
  theme_nature(base_size = 7.8) +
  theme(axis.text.x = element_text(size = 7),
        legend.position = c(0.28, 0.22))

# --- Row 3 Panel h: Cross-Context Alignment ---
c_map <- c(
  AREG_drops    = "AREG drops\n(GSE218732)",
  Il33_condKO   = "Il33 cKO\n(GSE218732)",
  ST2_condKO    = "ST2 cKO\n(GSE218732)",
  Il33_globalKO = "Il33 global KO\n(GSE109353)"
)
ext$c_lbl <- factor(c_map[ext$check], levels = unname(c_map))
ext_long <- rbind(
  data.frame(c_lbl = ext$c_lbl, metric = "Spearman rho", val = ext$spearman),
  data.frame(c_lbl = ext$c_lbl, metric = "Cosine",         val = ext$cosine)
)
ext_long$metric <- factor(ext_long$metric, levels = c("Spearman rho", "Cosine"))
agg_h <- aggregate(val ~ c_lbl + metric, ext_long, mean)
sign_h <- aggregate(same_direction ~ c_lbl, ext, mean)
sign_h$y_pos <- c(0.285, 0.368, 0.107, 0.087)
sign_h$lbl   <- sprintf("%.0f%% sign", sign_h$same_direction * 100)
sign_h$col   <- ifelse(sign_h$c_lbl == "Il33 global KO\n(GSE109353)", "#C8523A", c_picn_d)

p_h <- ggplot(ext_long, aes(x = c_lbl, y = val, fill = metric)) +
  geom_vline(xintercept = 3.5, colour = rule_c, linetype = "dashed", linewidth = 0.40) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(data = agg_h, position = position_dodge(width = 0.66, preserve = "single"), width = 0.54, colour = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.07, dodge.width = 0.66),
             shape = 21, size = 1.35, colour = ink, stroke = 0.24) +
  geom_text(data = sign_h, aes(x = c_lbl, y = y_pos, label = lbl, colour = col),
            inherit.aes = FALSE, size = 2.4, fontface = "bold", family = "Arial") +
  scale_colour_identity() +
  scale_fill_manual(values = c("Spearman rho" = c_picn, "Cosine" = f4_emr), name = NULL) +
  coord_cartesian(ylim = c(-0.11, 0.416)) +
  labs(title = "Cross-context alignment (2 studies)", x = NULL, y = "Alignment (\u03c1 / cosine)") +
  theme_nature(base_size = 7.8) +
  theme(axis.text.x = element_text(size = 7, lineheight = 0.90), legend.position = c(0.82, 0.88))
