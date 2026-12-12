source("panels4.R")
source("alignment.R")

geo_path <- file.path("..", "software", "geometry")
co   <- tab(file.path(geo_path, "coefficients.tsv"))
ft   <- tab(file.path(geo_path, "fitted.tsv"))
summ <- tab(file.path(geo_path, "summary.tsv"))
ins  <- tab(file.path(geo_path, "interventions.tsv"))
stopifnot(nrow(co) == 9, summ$rank == 2, summ$n_null == 7,
          max(abs(ft$Jw - ft$Jw_alt)) < summ$tolerance,
          summ$max_abs_fit_difference < summ$tolerance)

co$sender   <- sub(">.*", "", co$edge)
co$receptor <- sub(".*:", "", co$edge)
recs <- c("Tgfbr1_Tgfbr2", "Eng", "Itgb1", "Itgb5", "Acvrl1")
co <- co[order(co$sender, match(co$receptor, recs)), ]
stopifnot(table(co$sender)[["MG"]] == 5)

# Output identifiability lollipop
ident <- transform(ins, label = factor(selector,
                                       levels = c("one_edge", "MG_receptor", "MG_ligand"),
                                       labels = c("Single edge", "Receptor", "Aggregate")))
ident$text <- ifelse(ident$max_relative_null_projection < 1e-10,
                     sprintf("%.2e", ident$max_relative_null_projection),
                     sprintf("%.3f", ident$max_relative_null_projection))
id_plot <- ggplot(ident, aes(max_relative_null_projection, label)) +
  geom_vline(xintercept = summ$tolerance, linetype = "dashed", colour = g_dk, linewidth = 0.34) +
  geom_segment(aes(x = 1e-16, xend = max_relative_null_projection, yend = label, colour = identifiable), linewidth = 0.85) +
  geom_point(aes(colour = identifiable), size = 2.2) +
  geom_text(aes(x = ifelse(max_relative_null_projection < 1e-10, 2e-16, 1e-1),
                y = as.numeric(label) + 0.25, label = text,
                hjust = ifelse(max_relative_null_projection < 1e-10, 0, 1)),
            family = "Arial", size = 2.35, colour = ink) +
  scale_x_log10(limits = c(1e-16, 4), breaks = 10^c(-15, -10, -5, 0), labels = scales::label_log()) +
  scale_colour_manual(values = c("True" = c_picn_d, "False" = c_clay, "TRUE" = c_picn_d, "FALSE" = c_clay)) +
  labs(x = "Max relative null projection", y = NULL) +
  theme_nature(7.3)

# Slim paired channel weights (Nordic Steel-Blue vs Terracotta-Clay)
weights <- rbind(
  data.frame(solution = "Original",    channel = 1:9, w = co$w),
  data.frame(solution = "Alternative", channel = 1:9, w = co$w_alt)
)
weights$solution <- factor(weights$solution, levels = c("Original", "Alternative"))
weight_plot <- ggplot(weights, aes(channel, w, colour = solution)) +
  geom_hline(yintercept = 0, linewidth = 0.34, colour = mid) +
  geom_vline(xintercept = 5.5, colour = rule_c, linewidth = 0.34, linetype = "dashed") +
  geom_linerange(aes(ymin = 0, ymax = w), position = position_dodge(0.55), linewidth = 0.82) +
  geom_point(size = 1.45, position = position_dodge(0.55)) +
  scale_x_continuous(breaks = 1:9) +
  scale_y_continuous(breaks = c(-0.2, 0, 0.5, 0.9)) +
  scale_colour_manual(values = c(Original = c_picn, Alternative = c_clay), name = NULL) +
  labs(x = "Channel (1\u20135 MG, 6\u20139 OL)", y = "Weight") +
  theme_nature(7.1)

v <- seq(0.01, 0.99, 0.01)
curves <- do.call(rbind, lapply(c("Jw", "Jw_alt"), function(k) data.frame(value = quantile(ft[[k]], v), p = v, solution = k)))
fitted_plot <- ggplot(curves, aes(value, p, linetype = solution, colour = solution)) +
  geom_line(linewidth = 0.62) +
  scale_colour_manual(values = c(Jw = c_picn_d, Jw_alt = c_clay)) +
  scale_linetype_manual(values = c(Jw = 1, Jw_alt = 2)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  scale_x_continuous(breaks = scales::breaks_pretty(3)) +
  labs(x = "Fitted response", y = "Quantile") +
  theme_nature(7.1)

network <- function() {
  tx(8.2, 71.8, "Tgfb1", 7.3, ink, TRUE, "center")
  tx(31.0, 71.8, "MG receptors", 7.3, ink, TRUE, "center")
  colors <- c(c_picn_d, c_sage)
  ys <- seq(75.5, 105.5, length.out = 5)
  for (i in 1:2) {
    y <- c(82.5, 98.5)[i]
    gaussian(8.2, y, 10.8, 9.2, c("#D9F3FB", "#D6F4EB")[i], colors[i])
    tx(8.2, y, c("MG", "OL")[i], 7.6, c(c_picn_d,"#197B6B")[i], TRUE, "center")
    for (j in which(co$sender == c("MG", "OL")[i])) {
      k <- match(co$receptor[j], recs)
      arr(14.3, y, 22.4, ys[k] + ifelse(i == 1, -0.6, 0.6), colors[i], 0.65)
    }
  }
  for (i in 1:5) {
    rrect_g(23.1, ys[i] - 2.1, 15.2, 4.2, 0.9, if (i == 1) "#FCECE9" else "#F4F6F8",
            if (i == 1) c_clay else rule_c, 0.45)
    tx(30.7, ys[i], c("Tgfbr1/2", "Eng", "Itgb1", "Itgb5", "Acvrl1")[i], 6.7,
       if (i == 1) c_clay_d else ink, i == 1, "center")
  }
}

# True 1:1 SQUARE Held-out WT-KO agreement (eliminates flat panel 4b!)
p_c4 <- p_c +
  scale_colour_manual(values = c("BMMC" = c_picn, "BMB" = c_clay)) +
  coord_fixed(ratio = 1, xlim = c(-3.6, 6.4), ylim = c(-3.6, 6.4)) +
  labs(x = "Predicted WT \u2212 KO", y = "Observed WT \u2212 KO") +
  theme_nature(7.3)

p_g4 <- p_g +
  labs(y = expression(Delta * "MSE vs zero (%)")) +
  theme_nature(7.3) +
  theme(axis.text.x = element_text(size = 6.8),
        legend.position = "top", legend.margin = margin(0, 0, -2, 0), legend.box.spacing = mm(0.3))

p_h4 <- p_h +
  scale_fill_manual(values = c("Spearman rho" = c_indigo, "Cosine" = c_sage), name = NULL) +
  theme_nature(7.3) +
  theme(axis.text.x = element_text(size = 6.85),
        legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, -2, 0), legend.box.spacing = mm(0.3))

savefig(4, 152, function() {
  aligned(p_a,1,1,114,42.4, "a", "IL-33 response by ST2 status")
  aligned(p_c4,118,1,59,42.4,"b","Held-out response agreement",TRUE)

  hline(54.5)
  pushViewport(viewport(y = unit(1, "npc") + mm(9.5), just = "top"))
  mark(1, 67.2, "c", "Tgfb1 channel model")
  network()
  mark(43, 67.2, "d", "Equivalent fits")
  rect_g(47, 71.2, 2.3, 1.8, c_picn); tx(50.5, 72.1, "Original", 6.7)
  rect_g(63, 71.2, 2.3, 1.8, c_clay); tx(66.5, 72.1, "Alternative", 6.7)
  tx(117, 72.1, bquote(max*" |"*Delta*"fit| = "*.(round(summ$max_abs_fit_difference*1e15,2))*phantom(.)%*%10^{-15}), 6.6, mid, FALSE, "right")
  baseplot(weight_plot,42,74.5,40,105.5)
  baseplot(fitted_plot,83,74.5,35,105.5)
  aligned(id_plot,120,65.4,57,105.5, "e", "Output identifiability")

  popViewport()
  hline(108.7)
  aligned(p_g4,1,110.3,84,142.4, "f", "Tissue response prediction")
  aligned(p_h4,88,110.3,89,142.4, "g", "Cross-context alignment")
})
