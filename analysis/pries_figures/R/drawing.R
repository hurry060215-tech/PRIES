polyline <- function(x, y, col, lwd = 1) {
  grid.lines(mm(x), mm(H - y), gp = gp(col = col, lwd = lwd, linejoin = "round", lineend = "round"))
}

# Consistent method palette across ALL figures
pal <- c(
  "PRIES"       = c_picn,
  "OLS"         = f2_navy,
  "NNLS+L2"     = f2_mint,
  "LASSO"       = f2_lav,
  "Elastic Net" = f2_peach,
  "Indep. (NN)" = f3_rose,
  "Independent" = g_md,
  "NicheNet v2" = g_dk
)

hline <- function(y) ln(1, y, 177, y, rule_c, 0.48)

mark <- function(x, y, tag, title) {
  tx(x, y, tag, 10.2, ink, TRUE)
  tx(x + 4.3, y, title, 8.1, ink, TRUE)
}


pane <- function(p, x, y, w, h, id, title) {
  mark(x, y + 1.8, id, title)
  p <- p + labs(title = NULL) + theme(plot.margin = margin(1.2, 1.8, 1.2, 1.2))
  plotat(x, y + 4.6, w, h - 4.6, p)
}

gaussian <- function(x, y, w, h, fill, col) {
  a <- seq(0, 2 * pi, length.out = 90)
  v <- 1 + 0.14 * cos(3 * a + 0.4) + 0.08 * cos(5 * a)
  grid.polygon(mm(x + v * w * cos(a) / 2), mm(H - y + v * h * sin(a) / 2),
               gp = gp(fill = fill, col = col, lwd = 0.65))
}

dish <- function(x, y, w = 16.5, stim = FALSE) {
  sc <- w / 21
  fill_b <- if (stim) "#FCEBE6" else "#E6F2F9"
  fill_m <- if (stim) "#F8DCD5" else "#D3E8F5"
  oval(x, y + 2.4 * sc, w, 6.8 * sc, fill_b, ink, 0.65)
  rect_g(x - w / 2, y, w, 2.4 * sc, fill_b)
  for (i in c(-1, 1)) ln(x + i * w / 2, y, x + i * w / 2, y + 2.4 * sc, ink, 0.65)
  oval(x, y, w, 6.8 * sc, "#FAFCFE", ink, 0.65)
  oval(x, y + 0.7 * sc, w - 0.55 * sc, 4.8 * sc, fill_m, NA)
  for (j in 1:3) {
    u <- x + c(-4.2, 3.0, 0)[j] * sc
    v <- y + c(0, -0.35, 1.5)[j] * sc
    gaussian(u, v, 4.2 * sc, 1.6 * sc, "#8CD3EA", c_picn_d)
  }
  if (stim) {
    for (k in 1:3) oval(x + c(-5.6, 4.8, -0.8)[k] * sc, y + c(1.4, 1.2, -1.4)[k] * sc,
                        1.85 * sc, 1.85 * sc, f1_coral, c_clay_d, 0.45)
  }
}

strip <- function(x, y, values, w = 16, h = 2.6, p = pal_f1_div) {
  n <- length(values)
  for (j in seq_along(values)) rect_g(x + (j - 1) * w / n, y, w / n, h, p[values[j]], white, 0.25)
}

response_grid <- function(x, y, w = 18, h = 19) {
  v <- matrix(c(1,4,5,3,4,3,2,4,4,3,5,2,4,2,4,5,4,5,1,2,4,3,4,2,3,4,2,5,1,3,3,4,4,5,1,2,3,1,2,4,1,5,2,2,1,3,3,5), 8, 6)
  for (i in 1:nrow(v)) strip(x, y + (i - 1) * h / nrow(v), v[i, ], w, h / nrow(v))
}

signal_bars <- function(x, y, v, w = 17, h = 3.2, stroke = 1.55) {
  ln(x, y, x + w, y, g_md, 0.45)
  for (i in seq_along(v)) {
    xx <- x + (i - 0.5) * w / length(v)
    ln(xx, y, xx, y - h * v[i], if (v[i] > 0) f1_coral else c_picn, stroke)
  }
}

receptor_y <- function(x, y, s = 1, col = c_picn_d, cross = FALSE) {
  for (i in c(-1, 1)) {
    ln(x, y, x + i * 1.55 * s, y - 1.85 * s, col, 1.45)
    ln(x + i * 1.55 * s, y - 1.85 * s, x + i * 1.55 * s, y - 2.65 * s, col, 1.45)
  }
  ln(x, y, x, y + 2.3 * s, col, 1.45)
  if (cross) {
    ln(x - 2.4 * s, y + 2.1 * s, x + 2.4 * s, y - 2.2 * s, f1_coral, 1.65)
    ln(x - 2.4 * s, y - 2.2 * s, x + 2.4 * s, y + 2.1 * s, f1_coral, 1.65)
  }
}

draw_empty_set <- function(x, y, r = 1.15, col = mid) {
  oval(x, y, 2 * r, 2 * r, NA, col, 0.72)
  ln(x - r * 1.15, y + r * 1.15, x + r * 1.15, y - r * 1.15, col, 0.72)
}

response_bars <- c(-0.55, 0.88, 0.34, -0.95, 0.46, 0.76, -0.45, 0.25, -0.78)

source("workflow.R")

# Compact square-cell scorecard (coord_fixed, zero stretched slabs, crisp contrast)
scorecard <- function(df, ramp, title_txt, hero_label, hero_col) {
  df$txt_col <- ifelse(is.na(df$norm), mid, ink)
  ggplot(df, aes(metric, label)) +
    geom_tile(aes(fill = norm), width = 0.90, height = 0.90, colour = white, linewidth = 0.45) +
    geom_text(aes(label = txt, colour = txt_col,
                  fontface = ifelse(as.character(label) == hero_label, "bold", "plain")),
              family = "Arial", size = 2.26) +
    scale_colour_identity() +
    scale_fill_gradientn(colours = ramp, limits = c(0, 1), na.value = "#F2F4F6") +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_fixed(ratio = 0.72) +
    theme_nature(7.3) +
    theme(axis.text = element_text(size = 6.7, colour = ink),
          axis.text.x.top = element_text(face = "bold", size = 6.7),
          axis.line = element_blank(), axis.ticks = element_blank()) +
    labs(title = title_txt, x = NULL, y = NULL)
}
plot_nature_scorecard <- scorecard

# Compatibility aliases for graphical_abstract.R
receptor <- function(x, y, s = 1, cross = TRUE) receptor_y(x, y, s, mid, cross)
signal   <- signal_bars
rankbar  <- function(x, y, w = 15, h = 3) {
  for (i in 1:3) rect_g(x, y + (i - 1) * h, w * c(0.9, 0.56, 0.32)[i], h * 0.57, c(c_picn, f2_mint, g_md)[i])
}
