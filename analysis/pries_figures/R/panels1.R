source("style.R")
source("drawing.R")
hm    <- evidence("f2_heatmap.tsv")
diff  <- evidence("f2_differences.tsv")
ci    <- evidence("f2_ci.tsv")
err   <- evidence("f2_errors.tsv")
sc    <- tab(file.path(B_DIR, "asmc_gene_scatter.tsv"))
enr   <- tab(file.path(B_DIR, "asmc_donor_enriched.tsv"))

# --- Panel b: Borderless 23x23 Square Heatmaps ---
clamp_lim <- 1.5
hm13_all <- hm[hm$direction == "omit_IL13", ]
genes23  <- unique(hm13_all[order(hm13_all$gene_order), "gene"])

make_hm <- function(dir_name, title_txt, show_y = TRUE, show_leg = FALSE) {
  sub <- hm[hm$direction == dir_name, ]
  donors <- setdiff(unique(sub$unit), "Reference")
  donors <- donors[order(suppressWarnings(as.numeric(donors)))]
  sub$gene_f <- factor(sub$gene, levels = rev(genes23))
  sub$x_pos  <- ifelse(sub$unit == "Reference", 1.0, match(sub$unit, donors) + 1.65)
  sub$val_c  <- pmax(pmin(sub$value, clamp_lim), -clamp_lim)

  ggplot(sub, aes(x = x_pos, y = gene_f, fill = val_c)) +
    geom_tile(width = 0.92, height = 0.92, colour = NA) +
    scale_fill_gradientn(colours = pal_f1_div, limits = c(-clamp_lim, clamp_lim),
                         breaks = c(-1.5, 0, 1.5), name = expression(Delta * log[2] * "FC"),
                         guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(17, "mm"), barwidth = unit(2.1, "mm"),
                                                frame.colour = NA, ticks.colour = ink)) +
    scale_x_continuous(breaks = c(1.0, 13.15), labels = c("Ref", "22 donors"), expand = c(0.01, 0.01)) +
    coord_fixed(ratio = 1) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_nature(base_size = 7.8) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = if (show_y) element_text(size = 6.2, colour = ink) else element_blank(),
          axis.text.x = element_text(size = 7.0, colour = ink),
          legend.position = if (show_leg) "right" else "none",
          plot.margin = margin(0.6, 0.5, 0.6, 0.5))
}
p_b1 <- make_hm("omit_IL13",  "Omit IL-13",  TRUE,  FALSE)
p_b2 <- make_hm("omit_IL17A", "Omit IL-17A", FALSE, TRUE)

# --- Panel c: Donor-Mean Transfer Scatter ---
set.seed(42)
sc_plot <- sc
sc_plot$arm <- factor(sc_plot$arm, levels = c("Omit IL-13", "Omit IL-17A"))

p_c <- ggplot(sc_plot, aes(x = predicted, y = observed, colour = arm)) +
  geom_abline(slope = 1, intercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.40) +
  geom_point(size = 0.50, alpha = 0.32, stroke = 0) +
  stat_density_2d(bins = 5, linewidth = 0.28, alpha = 0.72) +

  annotate("text", x = -2.05, y = 1.84, label = sprintf("IL-13: r = %.2f",unique(sc$r[sc$arm=="Omit IL-13"])), hjust = 0, size = 2.52, family = "Arial", fontface = "bold", colour = c_picn_d) +
  annotate("text", x = -2.05, y = 1.08, label = sprintf("IL-17A: r = %.2f",unique(sc$r[sc$arm=="Omit IL-17A"])), hjust = 0, size = 2.52, family = "Arial", fontface = "bold", colour = "#C45643") +
  scale_colour_manual(values = c("Omit IL-13" = c_picn, "Omit IL-17A" = f1_coral)) +
  coord_cartesian(xlim = c(-2.25, 2.25), ylim = c(-2.25, 2.25)) +
  labs(title = "Donor-mean transfer (4,470)",
       x = expression("Predicted " * Delta * log[2] * "FC"),
       y = expression("Donor-mean obs. " * Delta * log[2] * "FC")) +
  theme_nature(base_size = 7.8)

# --- Panels d-f: Violins + Donor Dots ---
d_ctrl <- diff[diff$direction == "both" & diff$comparator %in% c("zero", "shuffled", "swapped"), ]
d_ctrl$comp <- factor(d_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                      labels = c("vs Zero", "vs Shuffled", "vs Wrong"))
ci_ctrl <- ci[ci$direction == "both" & ci$comparator %in% c("zero", "shuffled", "swapped"), ]
ci_ctrl$comp <- factor(ci_ctrl$comparator, levels = c("zero", "shuffled", "swapped"),
                       labels = c("vs Zero", "vs Shuffled", "vs Wrong"))

p_d <- ggplot(d_ctrl, aes(x = comp, y = difference, fill = comparator)) +
  geom_hline(yintercept = 0, colour = g_dk, linewidth = 0.38, linetype = "dashed") +
  geom_violin(width = 0.68, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_jitter(aes(colour = comparator), height = 0, width = 0.11, size = 1.05, shape = 16, alpha = 0.85) +
  geom_pointrange(data = ci_ctrl, aes(x = comp, y = mean, ymin = ci_lo, ymax = ci_hi),
                  inherit.aes = FALSE, colour = ink, fill = white, shape = 23, size = 0.36, linewidth = 0.52) +
  geom_text(data = ci_ctrl, aes(x = comp, y = 0.0042, label = sprintf("%.4f", mean)),
            inherit.aes = FALSE, size = 2.52, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(zero = c_picn_l, shuffled = f1_coral, swapped = f1_gold)) +
  scale_colour_manual(values = c(zero = c_picn_d, shuffled = "#C45643", swapped = "#B88928")) +
  coord_cartesian(ylim = c(-0.042, 0.008)) +
  labs(title = "Donor-paired specificity (n = 22)", x = NULL, y = expression(Delta * "MSE (PRIES \u2212 Ctrl)")) +
  theme_nature(base_size = 7.8)

enr$arm <- factor(enr$arm, levels = c("Omit IL-13", "Omit IL-17A"))
enr_mw <- enr[enr$model %in% c("Matched", "Wrong ligand"), ]
enr_mw$model <- factor(ifelse(enr_mw$model == "Matched", "PRIES", "Wrong"), levels = c("PRIES", "Wrong"))
sc_m <- aggregate(sign_top20 ~ arm + model, enr_mw, mean)
sc_m$y_lbl <- ifelse(sc_m$model == "PRIES", ifelse(sc_m$arm == "Omit IL-13", 102, 84), 38)

p_e <- ggplot(enr_mw, aes(x = arm, y = sign_top20 * 100, fill = model)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_point(aes(colour = model), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.0, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = model), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = sc_m, aes(y = y_lbl, label = sprintf("%.1f%%", sign_top20 * 100)),
            position = position_dodge(width = 0.64), size = 2.52, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("PRIES" = c_picn, "Wrong" = g_md)) +
  scale_colour_manual(values = c("PRIES" = c_picn_d, "Wrong" = g_dk)) +
  coord_cartesian(ylim = c(31, 118)) +
  labs(title = "Top-20% sign concordance", x = NULL, y = "Sign agreement (%)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.8, 0.85))

enr_m <- enr[enr$model == "Matched", ]
cor_l <- rbind(
  data.frame(arm = enr_m$arm, metric = "Pearson r",       val = enr_m$pearson_r),
  data.frame(arm = enr_m$arm, metric = "Spearman rho", val = enr_m$spearman_rho)
)
cor_l$metric <- factor(cor_l$metric, levels = c("Pearson r", "Spearman rho"))
cm <- aggregate(val ~ arm + metric, cor_l, median)
cm$y_lbl <- ifelse(cm$arm == "Omit IL-13",
                   ifelse(cm$metric == "Pearson r", 0.90, 0.71),
                   ifelse(cm$metric == "Pearson r", 0.60, 0.40))

p_f <- ggplot(cor_l, aes(x = arm, y = val, fill = metric)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_violin(position = position_dodge(width = 0.64), width = 0.56, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_point(aes(colour = metric), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.64),
             size = 1.0, shape = 16, alpha = 0.85) +
  stat_summary(aes(group = metric), fun = median, geom = "point", position = position_dodge(width = 0.64),
               shape = 21, size = 1.75, fill = white, colour = ink, stroke = 0.42) +
  geom_text(data = cm, aes(y = y_lbl, label = sprintf("%.2f", val)),
            position = position_dodge(width = 0.64), size = 2.52, family = "Arial", colour = ink) +
  scale_fill_manual(values = c("Pearson r" = c_picn, "Spearman rho" = f1_coral)) +
  scale_colour_manual(values = c("Pearson r" = c_picn_d, "Spearman rho" = "#C45643")) +
  coord_cartesian(ylim = c(-0.08, 1.05)) +
  labs(title = "Per-donor evaluation-gene corr.", x = NULL, y = "Correlation (4,470 genes)", fill = NULL, colour = NULL) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.75, 0.90))

# --- Row 4: g Illustrative IL-13 dumbbell + h Paired donor MSE slopegraph ---
hm13_ref <- hm13_all[hm13_all$unit == "Reference", c("gene", "value")]
hm13_obs <- aggregate(value ~ gene, hm13_all[hm13_all$unit != "Reference", ], mean)
db_df <- merge(hm13_ref, hm13_obs, by = "gene", suffixes = c("_pred", "_obs"))
db_df <- db_df[order(abs(db_df$value_obs), decreasing = TRUE)[1:10], ]
db_df <- db_df[order(db_df$value_obs), ]
db_df$gene_f <- factor(db_df$gene, levels = db_df$gene)

p_g <- ggplot(db_df, aes(y = gene_f)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_segment(aes(x = value_pred, xend = value_obs, yend = gene_f), colour = g_md, linewidth = 0.72) +
  geom_point(aes(x = value_pred, colour = "Predicted"), size = 2.1) +
  geom_point(aes(x = value_obs,  colour = "Observed"),  size = 2.1) +
  scale_colour_manual(values = c("Predicted" = c_picn, "Observed" = f1_coral), name = NULL) +
  labs(title = "Illustrative IL-13 genes (predicted vs donor-mean)", x = expression("Mean " * Delta * log[2] * "FC"), y = NULL) +
  theme_nature(base_size = 7.8) +
  theme(axis.text.y = element_text(size = 6.0, colour = ink), legend.position = c(0.78, 0.24))

err_b <- aggregate(cbind(zero, real) ~ donor, err[err$direction %in% c("omit_IL13", "omit_IL17A"), ], mean)
slp_df <- rbind(
  data.frame(donor = err_b$donor, state = "Zero", mse = err_b$zero),
  data.frame(donor = err_b$donor, state = "PRIES", mse = err_b$real)
)
slp_df$state <- factor(slp_df$state, levels = c("Zero", "PRIES"))
slp_m <- aggregate(mse ~ state, slp_df, mean)

p_h <- ggplot(slp_df, aes(x = state, y = mse)) +
  geom_line(aes(group = donor), colour = c_picn_l, linewidth = 0.48) +
  geom_point(aes(colour = state), size = 1.8, alpha = 0.85) +
  geom_line(data = slp_m, aes(group = 1), colour = ink, linewidth = 0.85) +
  geom_point(data = slp_m, colour = ink, fill = white, shape = 21, size = 2.3, stroke = 0.62) +
  scale_colour_manual(values = c("Zero" = f1_coral, "PRIES" = c_picn)) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(title = "Paired donor MSE (22 / 22 improved)", x = NULL, y = "Donor mean MSE") +
  theme_nature(base_size = 7.8)
