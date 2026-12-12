source("panels3.R")
source("alignment.R")

# Row 1 Panel a: Near-square treatment MSE panel
p_a3 <- ggplot(arm_df, aes(mean_mse, arm_f, colour = label)) +
  geom_errorbar(aes(xmin = lo_mse, xmax = hi_mse), orientation = "y",
                position = position_dodge(0.75), width = 0.14, linewidth = 0.42) +
  geom_point(position = position_dodge(0.75), size = 1.65) +
  scale_colour_manual(values = pal) +
  theme_nature(7.3) +
  theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0),
        legend.box.spacing = mm(0.3), legend.key.width = mm(2.2),
        legend.text = element_text(size = 6.65)) +
  labs(x = "Held-out MSE", y = NULL, colour = NULL) +
  guides(colour = guide_legend(nrow = 2))

# Row 1 Panel b: Near-square combined-arm trade-off
comb_df$lx <- c(PRIES = 0.0258, OLS = 0.0347, "NNLS+L2" = 0.030, LASSO = 0.038, "Elastic Net" = 0.039,
                "Indep. (NN)" = 0.032, Independent = 0.049)[as.character(comb_df$label)]
comb_df$ly <- c(PRIES = 86.2, OLS = 87.5, "NNLS+L2" = 93.2, LASSO = 84.6, "Elastic Net" = 81.8,
                "Indep. (NN)" = 101.2, Independent = 101.2)[as.character(comb_df$label)]
p_b3 <- ggplot(comb_df, aes(mean_mse, recall_at_k * 100, fill = label)) +
  annotate("segment", x = x_nn, xend = x_r, y = y_nn, yend = y_r,
           arrow = arrow(type = "closed", length = mm(1.0)), linewidth = 0.46, colour = c_picn_d) +
  annotate("segment", x = x_i, xend = x_r, y = y_i, yend = y_r,
           linetype = 2, colour = mid, linewidth = 0.35) +
  geom_segment(aes(xend = lx, yend = ly), colour = g_md, linewidth = 0.25) +
  geom_point(aes(size = ifelse(label == "PRIES", 2.4, 1.8)), shape = 21, colour = ink, stroke = 0.28) +
  scale_size_identity() +
  geom_label(aes(x = lx, y = ly, label = label, fontface = ifelse(label == "PRIES", "bold", "plain")),
             size = 2.25, fill = "white", linewidth = 0, label.padding = mm(0.05), family = "Arial") +
  annotate("text", x = 0.041, y = 95.8, label = sprintf("\u2212%.1f%%", pct_nn),
           size = 2.45, colour = c_picn_d, fontface = "bold", family = "Arial") +
  annotate("text", x = 0.047, y = 91.6, label = sprintf("\u2212%.1f%%", pct_ind),
           size = 2.30, colour = mid, family = "Arial") +
  scale_fill_manual(values = pal) +
  theme_nature(7.3) +
  labs(x = "Response MSE", y = "Recall@2 (%)") +
  coord_cartesian(xlim = c(0.022, 0.059), ylim = c(79, 103))

# Row 1 Panel c: Stacked paired combined-arm differences
cmp <- tab(file.path(B_DIR, "ismb_final_paired_stats.tsv"))
cmp <- cmp[grepl("OpenPool Combined", cmp$comparison, fixed = TRUE), ]
cmp$method <- factor(sub(".* - ", "", cmp$comparison),
                     levels = c("Indep_OLS", "Indep_Q_sum", "OLS"),
                     labels = c("Indep.", "Indep. (NN)", "OLS"))
pc1 <- ggplot(cmp[grepl("MSE", cmp$comparison), ], aes(mean, method)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = 2, linewidth = 0.32) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.24, colour = c_picn_d, linewidth = 0.56) +
  geom_point(size = 1.85, colour = c_picn_d) +
  scale_x_continuous(breaks = c(-0.03, -0.015, 0)) +
  theme_nature(7.1) + labs(x = expression(Delta * "MSE"), y = NULL)

pc2 <- ggplot(cmp[grepl("Recall", cmp$comparison), ], aes(mean * 100, method)) +
  geom_vline(xintercept = 0, colour = g_dk, linetype = 2, linewidth = 0.32) +
  geom_errorbar(aes(xmin = ci_lo * 100, xmax = ci_hi * 100), orientation = "y", width = 0.24, colour = c_clay_d, linewidth = 0.56) +
  geom_point(size = 1.85, colour = c_clay_d) +
  scale_x_continuous(breaks = c(-18, -9, 0), limits = c(-20, 2)) +
  theme_nature(7.1) + labs(x = expression(Delta * "Recall@2 (pp)"), y = NULL)

# Row 2 Panel e: Near-square collinearity simulation
sim <- tab(file.path(B_DIR, "collinearity_simulation.tsv"))
sim$label <- factor(c("PICN-Ridge" = "PRIES", "PICN-OLS" = "OLS", "PICN-NNLS" = "NNLS+L2", "Independent" = "Independent")[sim$method],
                    levels = c("PRIES", "OLS", "NNLS+L2", "Independent"))
sim_agg <- aggregate(sum_err ~ cosine + label, sim, mean)
p_sim <- ggplot(sim_agg, aes(cosine, sum_err, colour = label)) +
  geom_line(linewidth = 0.62) +
  geom_point(aes(shape = label), size = 1.55) +
  scale_colour_manual(values = pal) +
  scale_shape_manual(values = c(16, 1, 17, 15)) +
  theme_nature(7.3) +
  theme(legend.position = c(0.28, 0.72), legend.key.size = mm(3.0), legend.spacing.y = mm(0.18)) +
  labs(x = "Active-pair cosine similarity", y = "Aggregate sum error", colour = NULL, shape = NULL)

# Row 2 Panel f: Near-square IL-17A target ranks
rk17$rank[rk17$tool == "PRIES"] <- 1 + 29 * (1 - op17_picn$auroc)
nlabels <- c("PRIES\n(30)",
             sprintf("CytoSig\n(%d)", unique(nat17$n_candidates[nat17$tool == "CytoSig"])),
             sprintf("NicheNet\n(%d)", unique(nat17$n_candidates[nat17$tool == "NicheNet"])),
             sprintf("Lignature\n(%d)", unique(nat17$n_candidates[nat17$tool == "Lignature"])))
p_17 <- ggplot(rk17, aes(rank, tool, colour = tool)) +
  geom_point(position = position_jitter(width = 0, height = 0.18, seed = 42), size = 1.40, alpha = 0.75) +
  stat_summary(aes(group = tool), fun = median, geom = "point", orientation = "y",
               shape = 23, colour = ink, fill = white, size = 1.75, stroke = 0.48) +
  scale_colour_manual(values = c(c_picn_d, c_indigo, c_sage, c_ochre)) +
  scale_y_discrete(labels = nlabels) +
  scale_x_log10(breaks = c(1, 10, 100, 500)) +
  theme_nature(7.3) +
  labs(x = "Target rank (log scale)", y = NULL)

# Row 3 Panel g: Compact SQUARE-CELL rank-percentile matrix + companion Candidate Catalog Size bar!
i_df$tool <- factor(i_df$tool, levels = rev(levels(i_df$tool)))
i_df$txt  <- ifelse(is.na(i_df$pct), "NA", sprintf("%.1f", i_df$pct))
i_df$tcol <- ifelse(is.na(i_df$pct), mid, ink)
p_pct <- ggplot(i_df, aes(task_lbl, tool)) +
  geom_tile(aes(fill = pct), width = 0.90, height = 0.90, colour = white, linewidth = 0.45) +
  geom_text(aes(label = txt, colour = tcol,
                fontface = ifelse(tool == "PRIES" & !is.na(pct), "bold", "plain")),
            size = 2.4, family = "Arial") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = pal_seq_sage, limits = c(0, 100), na.value = "#F2F4F6") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add=.5)) +
  labs(x = NULL, y = NULL) +
  theme_nature(7.2) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(size = 6.7, face = "bold", lineheight = 0.95),
        axis.text.y = element_text(size = 6.8))

# Companion candidate-catalog denominator chart (explains candidate-pool differences!)
cat_df <- data.frame(
  tool = factor(c("Lignature", "NicheNet v2", "CytoSig", "PRIES"),
                levels = rev(c("PRIES", "CytoSig", "NicheNet v2", "Lignature"))),
  n_cand = c(
    unique(nat17$n_candidates[nat17$tool == "Lignature"]),
    unique(nat17$n_candidates[nat17$tool == "NicheNet"]),
    unique(nat17$n_candidates[nat17$tool == "CytoSig"]),
    30
  )
)
cat_cols <- c("PRIES" = c_picn, "CytoSig" = c_indigo, "NicheNet v2" = c_sage, "Lignature" = c_ochre)
p_cat <- ggplot(cat_df, aes(n_cand,tool,fill=tool)) +
  geom_col(width=.64,orientation="y") +
  geom_text(aes(label=prettyNum(n_cand,big.mark=",")),hjust=-.2,size=2.44,family="Arial",colour=ink) +
  scale_fill_manual(values=cat_cols) +
  scale_x_continuous(limits=c(0,max(cat_df$n_cand)*1.33),breaks=c(0,500,1000,1500),expand=c(0,0)) +
  scale_y_discrete(expand=expansion(add=.5)) +
  theme_nature(7.2) +
  theme(axis.text.y=element_text(size=6.85)) +
  labs(x="Candidates",y=NULL)

savefig(3,166,function() {
  aligned(p_a3,1,1,60,45.2,"a","Response error by treatment")
  aligned(p_b3,63,1,58,45.2,"b","Response vs ligand recovery")
  mark(123,2.8,"c","Combined-arm differences")
  plotat(122,6.2,55,27.4,pc1)
  baseplot(pc2,122,34,55,45.2)
  hline(56.6)
  pane(p_d+coord_fixed(ratio=.52),1,58.5,58,53,"d","Open pool (30 candidates)")
  aligned(p_sim,61,58.5,57,101.5,"e","Overlapping signatures")
  aligned(p_17,120,58.5,57,101.5,"f","IL-17A ranks in ASMC")
  hline(112.7)
  mark(1,116.3,"g","Target rank percentile (%)")
  mark(114,116.3,"h","Candidate library size")
  # Put the four catalogue bars exactly on the corresponding heatmap centres.
  top_space <- function(p) {
    tab <- ggplotGrob(p + theme(plot.margin=margin(.9,1.8,.9,1.2)))
    idx <- min(tab$layout$t[tab$layout$name=="panel"])
    convertHeight(sum(tab$heights[seq_len(idx-1)]), "mm", TRUE)
  }
  stopifnot(identical(levels(i_df$tool),levels(cat_df$tool)))
  baseplot(p_pct,1,119,110,155.7)
  baseplot(p_cat,114,119+top_space(p_pct)-top_space(p_cat),63,155.7)
})
