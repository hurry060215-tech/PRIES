source("panels1.R")
source("alignment.R")

# Ordered reference and donor profiles share a single diverging scale.
heatmap_pair <- function() {
  u <- unique(hm[hm$unit != "Reference", "unit"])
  u <- c("Reference", u[order(as.numeric(u))])
  stopifnot(length(u) == 23, length(genes23) == 23)
  colfun <- colorRamp(pal_f1_div)
  dy <- 1.90; dx <- 1.62; top <- 49.0
  for (j in 1:2) {
    x0 <- c(14.5, 56.0)[j]
    tx(x0 + 18.8, 46.8, c("Omit IL-13", "Omit IL-17A")[j], 7.6,
       if (j == 1) c_picn_d else c_clay_d, TRUE, "center")
    d <- hm[hm$direction == c("omit_IL13", "omit_IL17A")[j], ]
    for (i in 1:23) {
      if (j == 1) tx(x0 - 0.8, top + (i - 0.5) * dy, genes23[i], 6.55, ink, FALSE, "right")
      v <- d[d$gene_order == i, ]
      vv <- v$value[match(u, v$unit)]
      stopifnot(!anyNA(vv))
      rgbm <- colfun(pmin(1, pmax(0, 0.5 + vv / 3)))
      for (k in 1:23) {
        rect_g(x0 + (k - 1) * dx + ifelse(k == 1, 0, 0.65), top + (i - 1) * dy,
               dx - 0.06, dy - 0.06,
               rgb(rgbm[k, 1], rgbm[k, 2], rgbm[k, 3], maxColorValue = 255))
      }
    }
    tx(x0 + 0.6, top + 23 * dy + 2.0, "Ref", 6.6, ink, FALSE, "center")
    tx(x0 + 19.6, top + 23 * dy + 2.0, "22 donors", 6.8, mid, FALSE, "center")
  }
  # Compact colorbar right beside Omit IL-17A
  for (k in 0:79) {
    cm <- colfun(1 - k / 79)
    rect_g(95.4, 57.5 + 23 * k / 80, 2.0, 23 / 80 + 0.04,
           rgb(cm[1], cm[2], cm[3], maxColorValue = 255))
  }
  for (k in 1:3) tx(97.9, c(57.5, 69.0, 80.5)[k], c("+1.5", "0", "\u22121.5")[k], 6.4)
  tx(99.0, 54.0, expression(Delta * log[2] * "FC"), 6.4, ink, FALSE, "center")
}

# Refine Row 3 compact upright panels (4 balanced panels across 178 mm -> ZERO flat pancakes!)
p_d1 <- p_d +
  scale_fill_manual(values = c(zero = c_picn_l, shuffled = f1_peach, swapped = "#FFEAC1")) +
  scale_colour_manual(values = c(zero = c_picn_d, shuffled = "#DF7461", swapped = "#C98A26")) +
  labs(y = expression(Delta * "MSE vs control")) +
  theme_nature(7.6)

p_f1 <- p_f +
  scale_fill_manual(values = c("Pearson r" = c_picn, "Spearman rho" = f1_coral)) +
  scale_colour_manual(values = c("Pearson r" = c_picn_d, "Spearman rho" = c_clay_d)) +
  scale_x_discrete(labels = c("IL-13", "IL-17A")) +
  labs(y = "Correlation") +
  theme_nature(7.4) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, -2, 0), legend.box.spacing = mm(0.4),
        legend.text = element_text(size = 6.9))

p_c1 <- p_c +
  scale_colour_manual(values = c("Omit IL-13" = c_picn, "Omit IL-17A" = f1_coral)) +
  coord_fixed(ratio = 1, xlim = c(-2.25, 2.25), ylim = c(-2.25, 2.25)) +
  labs(x = expression("Predicted " * Delta * log[2] * "FC"), y = "Donor-mean obs.") +
  theme_nature(7.4)

p_e1 <- p_e +
  scale_fill_manual(values = c("PRIES" = c_picn, "Wrong" = g_md)) +
  scale_colour_manual(values = c("PRIES" = c_picn_d, "Wrong" = g_dk)) +
  scale_x_discrete(labels = c("IL-13", "IL-17A")) +
  labs(y = "Sign agreement (%)") +
  theme_nature(7.4) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, -2, 0), legend.box.spacing = mm(0.4),
        legend.text = element_text(size = 6.9))

p_h1 <- p_h +
  labs(y = "Omission MSE") +
  theme_nature(7.4)

savefig(1, 154, function() {
  workflow()
  mark(1.0, 44.0, "b", "Fixed-reference transfer")
  heatmap_pair()
  pane(p_d1, 106.5, 42.2, 70.5, 53.5, "c", "Specificity across donors")
  hline(97.2)
  aligned(p_f1, 1, 99, 42.5, 142.7, "d", "Donor agreement")
  aligned(p_c1,45, 99, 46.5, 142.7, "e", "Donor-mean fit", TRUE)
  aligned(p_e1,93, 99, 42.5, 142.7, "f", "Response direction")
  aligned(p_h1,137,99, 40.0, 142.7, "g", "Paired donor MSE")
  tx(175.5,105.8,sprintf("%d/%d improved",sum(err_b$real<err_b$zero),nrow(err_b)),6.65,c_picn_d,TRUE,"right")
})
