source("style.R")
source("drawing.R")
refs  <- reference("reference_units.tsv")
cv    <- reference("context_units.tsv")
op_s  <- tab(file.path(B_DIR, "openpool30_extended_summary.tsv"))
op_u  <- tab(file.path(B_DIR, "openpool30_extended_units.tsv"))
nat_s <- tab(file.path(B_DIR, "native_multicohort_summary.tsv"))
nat_u <- tab(file.path(B_DIR, "native_multicohort_units.tsv"))

m_map <- c(
  Ridge       = "PRIES",
  Joint_OLS   = "OLS",
  Full_PICN   = "NNLS+L2",
  LASSO       = "LASSO",
  ElasticNet  = "Elastic Net",
  Indep_Q_sum = "Indep. (NN)",
  Indep_OLS   = "Independent",
  NicheNet_v2 = "NicheNet v2"
)
f3_cols <- c(
  "PRIES"        = c_picn,
  "OLS"         = f3_peri,
  "NNLS+L2"     = f3_aqua,
  "LASSO"       = f3_gold,
  "Elastic Net" = f3_lav,
  "Indep. (NN)" = f3_rose,
  "Independent" = g_md,
  "NicheNet v2" = g_lt,
  "CytoSig"     = f3_peri,
  "Lignature"   = f3_gold
)

# --- Panel a: Cross-cohort reference transfer lollipop ---
u <- refs[refs$reference %in% c("study_pool", "matched"), ]
u <- reshape(u[c("dataset", "endpoint", "unit", "reference", "mse")],
             direction = "wide", idvar = c("dataset", "endpoint", "unit"), timevar = "reference")
u$delta <- u$mse.study_pool - u$mse.matched
names0 <- c("GSE123603 combined_response", "GSE146374 combined_response",
            "GSE146374 conditional_omission", "GSE46903 paired_IL4", "GSE46903 IL4_increment")
lbl <- c("GSE123603 Comb.", "GSE146374 Comb.", "GSE146374 Omit", "GSE46903 IL-4", "GSE46903 Incr.")
u$y <- match(paste(u$dataset, u$endpoint), rev(names0))
u$j <- u$y + ave(u$y, interaction(u$dataset, u$endpoint),
                 FUN = function(z) if (length(z) == 1) 0 else seq(-0.14, 0.14, length.out = length(z)))
u$regime <- ifelse(u$dataset == "GSE46903", "pool_wins", "matched_wins")
agg_a <- aggregate(delta ~ y + regime, u, mean)
agg_a_max <- aggregate(delta ~ y, u, max)
agg_a_min <- aggregate(delta ~ y, u, min)
agg_a$lbl <- sprintf("%+.3f", agg_a$delta)
agg_a$lbl_x <- ifelse(agg_a$delta >= 0,
                      pmax(agg_a$delta, agg_a_max$delta[match(agg_a$y, agg_a_max$y)]) + 0.015,
                      pmin(agg_a$delta, agg_a_min$delta[match(agg_a$y, agg_a_min$y)]) - 0.015)

p_a <- ggplot(u, aes(delta, j)) +
  geom_hline(yintercept = 2.5, colour = rule_c, linewidth = 0.35, linetype = "11") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = g_dk, linewidth = 0.38) +
  geom_segment(data = agg_a, aes(x = 0, xend = delta, y = y, yend = y, colour = regime), inherit.aes = FALSE, linewidth = 0.82) +
  geom_point(aes(colour = regime), shape = 16, size = 1.20, alpha = 0.65) +
  geom_point(data = agg_a, aes(x = delta, y = y, fill = regime), inherit.aes = FALSE, shape = 23, size = 2.0, colour = ink, stroke = 0.34) +
  geom_text(data = agg_a, aes(x = lbl_x, y = y, label = lbl, hjust = ifelse(delta >= 0, 0, 1)),
            inherit.aes = FALSE, size = 2.45, colour = ink, family = "Arial") +
  scale_colour_manual(values = c(matched_wins = c_picn, pool_wins = f3_rose)) +
  scale_fill_manual(values = c(matched_wins = c_picn, pool_wins = f3_rose)) +
  scale_y_continuous(breaks = 1:5, labels = rev(lbl), limits = c(0.45, 5.55)) +
  scale_x_continuous(breaks = c(-0.1, 0, 0.1, 0.2, 0.3), limits = c(-0.16, 0.36)) +
  labs(title = "Cross-cohort transfer", x = expression(Delta * "MSE (Pooled \u2212 task-specific)"), y = NULL) +
  theme_nature(base_size = 7.8)

# --- Panel b: Combined-arm trade-off scatter (EXACT full-precision -20.3% & -47.2%!) ---
comb_df <- op_s[op_s$arm == "Combined" &
                op_s$method %in% c("Ridge", "Joint_OLS", "Full_PICN", "LASSO", "ElasticNet", "Indep_Q_sum", "Indep_OLS"), ]
comb_df$label <- factor(m_map[comb_df$method],
                        levels = c("PRIES", "OLS", "NNLS+L2", "LASSO", "Elastic Net", "Indep. (NN)", "Independent"))
c_off <- list(
  "PRIES"        = c(-0.0005, -2.5),
  "OLS"         = c(0.0022,  0.4),
  "NNLS+L2"     = c(0.0020,  2.4),
  "LASSO"       = c(0.0020,  0.3),
  "Elastic Net" = c(0.0020, -0.6),
  "Indep. (NN)" = c(-0.0014, 2.2),
  "Independent" = c(-0.0016, -2.6)
)
comb_df$lx <- mapply(function(m, x) x + c_off[[as.character(m)]][1], comb_df$label, comb_df$mean_mse)
comb_df$ly <- mapply(function(m, y) y * 100 + c_off[[as.character(m)]][2], comb_df$label, comb_df$recall_at_k)
comb_df$hj <- ifelse(comb_df$label %in% c("Indep. (NN)", "Independent", "PRIES"), 1, 0)

x_r <- comb_df$mean_mse[comb_df$method == "Ridge"]
y_r <- comb_df$recall_at_k[comb_df$method == "Ridge"] * 100
x_nn <- comb_df$mean_mse[comb_df$method == "Indep_Q_sum"]
y_nn <- comb_df$recall_at_k[comb_df$method == "Indep_Q_sum"] * 100
x_i <- comb_df$mean_mse[comb_df$method == "Indep_OLS"]
y_i <- comb_df$recall_at_k[comb_df$method == "Indep_OLS"] * 100

pct_nn  <- (1 - x_r / x_nn) * 100
pct_ind <- (1 - x_r / x_i) * 100

p_b <- ggplot(comb_df, aes(x = mean_mse, y = recall_at_k * 100, fill = label)) +
  geom_segment(x = x_i, y = y_i, xend = x_r, yend = y_r,
               inherit.aes = FALSE, colour = g_dk, linewidth = 0.50, linetype = "dashed",
               arrow = arrow(length = unit(1.25, "mm"), type = "closed")) +
  geom_segment(x = x_nn, y = y_nn, xend = x_r, yend = y_r,
               inherit.aes = FALSE, colour = c_picn_d, linewidth = 0.62,
               arrow = arrow(length = unit(1.25, "mm"), type = "closed")) +
  annotate("text", x = (x_nn + x_r) / 2 + 0.0015, y = (y_nn + y_r) / 2 + 1.4,
           label = sprintf("\u2212%.1f%%", pct_nn), size = 2.55, fontface = "bold", colour = c_picn_d, family = "Arial", hjust = 0) +
  annotate("text", x = (x_i + x_r) / 2 + 0.001, y = (y_i + y_r) / 2 - 2.3,
           label = sprintf("\u2212%.1f%%", pct_ind), size = 2.45, fontface = "bold", colour = mid, family = "Arial", hjust = 0) +
  geom_point(aes(size = ifelse(label == "PRIES", 3.1, 2.1)), shape = 21, colour = ink, stroke = 0.30) + scale_size_identity() +
  geom_text(aes(x = lx, y = ly, label = label, hjust = hj, fontface = ifelse(label == "PRIES", "bold", "plain")),
            colour = ink, size = 2.45, family = "Arial") +
  scale_fill_manual(values = f3_cols) +
  coord_cartesian(xlim = c(0.022, 0.060), ylim = c(80, 103)) +
  labs(title = "Combined-arm trade-off", x = "Response MSE", y = "Recall@2 (%)") +
  theme_nature(base_size = 7.8)

# --- Panel c: Per-Query Waterfall ---
u_r <- op_u[op_u$method == "Ridge", c("arm", "donor", "mse")]
u_i <- op_u[op_u$method == "Indep_OLS", c("arm", "donor", "mse")]
wf  <- merge(u_r, u_i, by = c("arm", "donor"), suffixes = c("_picn", "_ind"))
wf$pct <- 100 * (wf$mse_picn - wf$mse_ind) / wf$mse_ind
wf$arm_f <- factor(wf$arm, levels = c("IL13", "IL17", "Combined"), labels = c("IL-13", "IL-17A", "Combined"))
wf <- wf[order(wf$pct), ]
wf$idx <- seq_len(nrow(wf))

p_c <- ggplot(wf, aes(x = idx, y = pct, fill = arm_f)) +
  geom_hline(yintercept = 0, colour = ink, linewidth = 0.38) +
  geom_col(width = 0.84, colour = NA) +
  annotate("text", x = 65, y = -76, label = sprintf("%d / %d (med. %.1f%%)",
                                                    sum(wf$pct < 0), nrow(wf), median(wf$pct)),
           hjust = 1, size = 2.0, family = "Arial", fontface = "bold", colour = c_picn_d) +
  scale_fill_manual(values = c("IL-13" = c_picn, "IL-17A" = f3_rose, "Combined" = f3_gold), name = NULL) +
  coord_cartesian(ylim = c(-85, 6)) +
  labs(title = "66 donor\u2013arm queries (22 donors)", x = "Sorted donor\u2013arm queries", y = expression(Delta * "MSE vs Indep. (%)")) +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.77, 0.36))

# --- Panel d: Borderless Square-Tile 30-Pool Scorecard ---
op_all <- op_s[op_s$arm == "All_3_arms" & op_s$method != "Zero", ]
op_all$label <- factor(m_map[op_all$method],
                       levels = rev(c("PRIES", "OLS", "NNLS+L2", "LASSO", "Elastic Net",
                                      "Indep. (NN)", "Independent", "NicheNet v2")))
mets3 <- list(
  list(col = "mean_mse",    lbl = "MSE",    inv = TRUE,  fmt = function(x) sprintf("%.5f", x)),
  list(col = "recall_at_k", lbl = "Recall", inv = FALSE, fmt = function(x) sprintf("%.1f%%", x * 100)),
  list(col = "ap",          lbl = "AP",     inv = FALSE, fmt = function(x) sprintf("%.2f", x)),
  list(col = "auroc",       lbl = "AUC",    inv = FALSE, fmt = function(x) sprintf("%.2f", x))
)
sc3 <- do.call(rbind, lapply(mets3, function(mt) {
  v <- op_all[[mt$col]]; fin <- is.finite(v)
  vv <- if (mt$inv) -v else v
  rng <- range(vv[fin])
  nm <- if (diff(rng) > 1e-12) (vv - rng[1]) / diff(rng) else rep(0.5, length(v))
  data.frame(label = op_all$label, metric = mt$lbl, norm = ifelse(fin, nm, NA_real_),
             txt = ifelse(fin, mt$fmt(v), "\u2014"), stringsAsFactors = FALSE)
}))
sc3$metric <- factor(sc3$metric, levels = c("MSE", "Recall", "AP", "AUC"))
p_d <- plot_nature_scorecard(sc3, pal_f3_sq, "30-pool scorecard", hero_label = "PRIES", hero_col = c_picn_d)

# --- Panel e: Per-Arm Open-Pool MSE ---
arm_df <- op_s[op_s$arm %in% c("IL13", "IL17", "Combined") &
               op_s$method %in% c("Ridge", "Joint_OLS", "Full_PICN", "Indep_Q_sum", "Indep_OLS"), ]
arm_df$label <- factor(m_map[arm_df$method], levels = c("PRIES", "OLS", "NNLS+L2", "Indep. (NN)", "Independent"))
arm_df$arm_f <- factor(arm_df$arm, levels = c("IL13", "IL17", "Combined"), labels = c("IL-13", "IL-17A", "Combined"))

p_e <- ggplot(arm_df, aes(x = arm_f, y = mean_mse, fill = label)) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA) +
  geom_errorbar(aes(ymin = lo_mse, ymax = hi_mse),
                position = position_dodge(width = 0.78, preserve = "single"), width = 0.22, linewidth = 0.26, colour = ink) +
  scale_fill_manual(values = f3_cols[c("PRIES", "OLS", "NNLS+L2", "Indep. (NN)", "Independent")], name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, 0.145)) +
  labs(title = "Open-pool MSE by arm", x = NULL, y = "Mean response MSE") +
  theme_nature(base_size = 7.8) +
  theme(legend.position = c(0.56, 0.88), legend.direction = "horizontal") +
  guides(fill = guide_legend(nrow = 2))

# --- Panel f: Asthma CV ---
cschemes <- c("pooled", "matched", "half")
train <- cv[cv$split == "training_CV", ]
base_cv <- train[train$scheme == "pooled", c("donor", "mse")]
train$delta <- train$mse - base_cv$mse[match(train$donor, base_cv$donor)]
train$x0 <- match(train$scheme, cschemes)
train$x  <- train$x0 + unit_offset(train$donor, 0.12)
agg_f <- aggregate(delta ~ scheme + x0, train, mean)
agg_f$lbl <- c("Ref", sprintf("%+.4f", agg_f$delta[2]), sprintf("%+.4f", agg_f$delta[3]))

p_f <- ggplot(train, aes(x, delta)) +
  geom_hline(yintercept = 0, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_line(aes(group = donor), colour = g_pale, linewidth = 0.22) +
  geom_violin(aes(x = x0, fill = scheme, group = scheme), width = 0.56, colour = NA, alpha = 0.42, trim = TRUE) +
  geom_point(aes(colour = scheme), shape = 16, size = 0.90, alpha = 0.75) +
  geom_point(data = agg_f, aes(x = x0, y = delta), inherit.aes = FALSE, shape = 23, size = 1.80, fill = white, colour = ink, stroke = 0.38) +
  geom_text(data = agg_f, aes(x = x0, y = max(train$delta) * 1.12, label = lbl),
            inherit.aes = FALSE, size = 2.45, colour = ink, family = "Arial") +
  scale_fill_manual(values = c(pooled = c_picn, matched = f3_rose, half = f3_gold)) +
  scale_colour_manual(values = c(pooled = c_picn_d, matched = "#C84E73", half = "#C99A3B")) +
  scale_x_continuous(breaks = 1:3, labels = c("Pooled", "Asthma", "50:50"), limits = c(0.5, 3.5)) +
  coord_cartesian(ylim = c(-0.0011, max(train$delta) * 1.24)) +
  labs(title = "Asthma CV (n = 45 donors)", x = NULL, y = expression(Delta * "MSE vs Pooled")) +
  theme_nature(base_size = 7.8)

# --- Row 3 Panel g: ASMC IL-17A Target Rank Violin ---
nat17 <- nat_u[nat_u$dataset == "GSE146374" & nat_u$target == "IL17A", ]
nat17$tool <- ifelse(nat17$method == "CytoSig_native", "CytoSig",
              ifelse(nat17$method == "NicheNet_v2_native", "NicheNet", "Lignature"))
op17_picn <- op_u[op_u$arm == "IL17" & op_u$method == "Ridge", ]
picn17_rk <- data.frame(tool = "PRIES", rank = pmax(1, round(1 + (1 - op17_picn$auroc) * 29)))
rk17 <- rbind(picn17_rk, data.frame(tool = nat17$tool, rank = nat17$rank))
rk17$tool <- factor(rk17$tool, levels = c("PRIES", "CytoSig", "NicheNet", "Lignature"))

p_g <- ggplot(rk17, aes(x = tool, y = rank, fill = tool)) +
  geom_violin(width = 0.68, colour = NA, alpha = 0.45, trim = TRUE) +
  geom_jitter(aes(colour = tool), width = 0.11, size = 0.95, shape = 16, alpha = 0.85) +
  stat_summary(fun = median, geom = "point", shape = 21, size = 1.85, fill = white, colour = ink, stroke = 0.44) +
  scale_fill_manual(values = c("PRIES" = c_picn, "CytoSig" = f3_peri, "NicheNet" = f3_aqua, "Lignature" = f3_gold)) +
  scale_colour_manual(values = c("PRIES" = c_picn_d, "CytoSig" = "#5B80CE", "NicheNet" = "#399AA3", "Lignature" = "#C99A3B")) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  labs(title = "ASMC IL-17A rank", x = NULL, y = "Target rank (log10)") +
  theme_nature(base_size = 7.8) +
  theme(axis.text.x = element_text(size = 5.8, angle = 22, hjust = 1))

# --- Row 3 Panel h: CRISP LARGE-FONT 3x6 NATIVE TOP-1% HEATMAP (median ranks in caption/Supplement!) ---
tasks <- c("ASMC\nIL-13", "ASMC\nIL-17A", "Mac\nIL-4",
           "Mac\nIL-6", "Mono\nIL-4", "Mono\nIncr.")
t_key <- function(ds, tgt) {
  if (ds == "GSE146374" && tgt == "IL13")  return(tasks[1])
  if (ds == "GSE146374" && tgt == "IL17A") return(tasks[2])
  if (ds == "GSE123603" && tgt == "IL4")   return(tasks[3])
  if (ds == "GSE123603" && tgt == "IL6")   return(tasks[4])
  if (ds == "GSE46903_paired_IL4")         return(tasks[5])
  if (ds == "GSE46903_IL4_increment")      return(tasks[6])
  NA
}
nat_s$task_lbl <- mapply(t_key, nat_s$dataset, nat_s$target)
nat_s$m_lbl <- ifelse(nat_s$method == "CytoSig_native", "CytoSig",
               ifelse(nat_s$method == "NicheNet_v2_native", "NicheNet v2", "Lignature"))
grid_h <- expand.grid(task_lbl = tasks, m_lbl = c("CytoSig", "NicheNet v2", "Lignature"), stringsAsFactors = FALSE)
grid_h <- merge(grid_h, nat_s[, c("task_lbl", "m_lbl", "top1", "median_rank", "mrr", "mean_pct_rank")],
                by = c("task_lbl", "m_lbl"), all.x = TRUE)
grid_h$task_lbl <- factor(grid_h$task_lbl, levels = tasks)
grid_h$m_lbl    <- factor(grid_h$m_lbl, levels = rev(c("CytoSig", "NicheNet v2", "Lignature")))
grid_h$txt      <- ifelse(is.na(grid_h$top1), "\u2014", sprintf("%.0f%%", grid_h$top1 * 100))

p_h <- ggplot(grid_h, aes(x = task_lbl, y = m_lbl)) +
  geom_tile(aes(fill = mrr), width = 0.90, height = 0.90, colour = white, linewidth = 0.65) +
  geom_text(aes(label = txt, fontface = ifelse(!is.na(top1) & top1 > 0.5, "bold", "plain")),
            colour = ink, size = 2.35, family = "Arial") +
  scale_fill_gradientn(colours = pal_f3_sq, limits = c(0, 1), breaks = c(0, 0.5, 1.0),
                       na.value = "#F2F4F6", name = "MRR",
                       guide = guide_colorbar(display="rectangles",nbin=72,barheight = unit(16, "mm"), barwidth = unit(2.1, "mm"),
                                              frame.colour = NA, ticks.colour = ink)) +
  coord_fixed(ratio = 1) +
  labs(title = "Native libraries: Top-1% (6 contrasts)", x = NULL, y = NULL) +
  theme_nature(base_size = 7.8) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.6, colour = ink, lineheight = 0.90),
        axis.text.y = element_text(size = 6.2, colour = ink),
        legend.position = "right")

# --- Row 3 Panel i: NON-TRUNCATED (0-100%) RANK PERCENTILE BARS ---
op_pct <- op_s[op_s$arm %in% c("IL13", "IL17") & op_s$method == "Ridge", ]
picn_rows <- data.frame(task_lbl = ifelse(op_pct$arm == "IL13", tasks[1], tasks[2]),
                        tool = "PRIES", pct = op_pct$auroc * 100, stringsAsFactors = FALSE)
nat_pct <- data.frame(task_lbl = nat_s$task_lbl, tool = nat_s$m_lbl, pct = nat_s$mean_pct_rank * 100, stringsAsFactors = FALSE)
i_df <- expand.grid(task_lbl = tasks, tool = c("PRIES", "CytoSig", "NicheNet v2", "Lignature"), stringsAsFactors = FALSE)
i_df <- merge(i_df, rbind(picn_rows, nat_pct), by = c("task_lbl", "tool"), all.x = TRUE)
i_df$task_lbl <- factor(i_df$task_lbl, levels = tasks)
i_df$tool     <- factor(i_df$tool, levels = c("PRIES", "CytoSig", "NicheNet v2", "Lignature"))

p_i <- ggplot(i_df, aes(x = task_lbl, y = pct, fill = tool)) +
  geom_hline(yintercept = 50, colour = g_dk, linetype = "dashed", linewidth = 0.38) +
  geom_col(position = position_dodge(width = 0.78, preserve = "single"), width = 0.66, colour = NA, na.rm = TRUE) +
  scale_fill_manual(values = c("PRIES" = c_picn, "CytoSig" = f3_peri, "NicheNet v2" = f3_aqua, "Lignature" = f3_gold), name = NULL) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0, 122)) +
  labs(title = "Rank percentile (6 contrasts)", x = NULL, y = "Rank percentile (%)") +
  theme_nature(base_size = 7.8) +
  theme(axis.text.x = element_text(size = 5.3, colour = ink, lineheight = 0.88),
        legend.position = c(0.50, 0.94), legend.direction = "horizontal") +
  guides(fill = guide_legend(nrow = 2))
