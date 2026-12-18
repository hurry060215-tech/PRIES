# ==============================================================================
# theme_scop.R
# Unified luminous low-saturation SCOP / thisplot visual design system for
# PRIES v15 Figures 1 & 2 (178 mm double-column print width, white background).
# ==============================================================================

if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}

suppressPackageStartupMessages({
  library(grid)
  library(ggplot2)
  library(scales)
})

# --- Luminous Low-Saturation SCOP / thisplot Palette --------------------------
PAL <- list(
  ink       = "#1C303E",
  mid       = "#526776",
  muted     = "#8A9BA8",
  rule      = "#DFE8EE",
  wash      = "#F4F9FC",
  white     = "#FFFFFF",

  # Hero & semantic colors (airy, luminous, print-safe)
  pries     = "#3DAAD6", pries_dk  = "#1876A1", pries_lt  = "#D2EFFA", pries_bg = "#EEF8FC",
  mint      = "#5CC8AD", mint_dk   = "#259177", mint_lt   = "#D4F3EB", mint_bg  = "#EFFAF6",
  apricot   = "#F0A158", apricot_dk= "#BF6B1E", apricot_lt= "#FDE5CD", apricot_bg="#FEF6EE",
  coral     = "#E57363", coral_dk  = "#B84334", coral_lt  = "#FADCD7", coral_bg = "#FDF2F0",
  lavender  = "#8E9BE0", lav_dk    = "#5A68B8", lav_lt    = "#E2E6FA", lav_bg   = "#F3F5FD",
  amber     = "#EDBC5D", amber_dk  = "#B88422", amber_lt  = "#FCF0D2",
  plum      = "#CE94C7", plum_dk   = "#975990", plum_lt   = "#F3E3F1",
  slate     = "#9CB0BE", slate_dk  = "#627786", slate_lt  = "#E6EEF3",
  zero      = "#D9E4EC", zero_dk   = "#7A8E9D"
)

# Diverging mini-matrix tones (for crisp vector matrix glyphs in Fig. 1)
PAL_MAT <- c("#3B99CB", "#8FD0EC", "#F9FBFD", "#FABEA6", "#E57363")

# --- Millimeter Coordinate Primitives (top-down y in mm) ----------------------
mm  <- function(v) unit(v, "mm")
top <- function(v) unit(1, "npc") - mm(v)

tx <- function(x, y, label, size = 6.5, col = PAL$ink, face = 1,
               align = "left", rot = 0, lh = 1.05) {
  grid.text(label, mm(x), top(y), just = c(align, "centre"), rot = rot,
            gp = gpar(fontsize = size, col = col, fontface = face, lineheight = lh))
}

tag_mm <- function(x, y, tag) {
  tx(x, y, tag, size = 10.5, col = "#111D27", face = 2, align = "left")
}

box_mm <- function(x, y, w, h, fill, col = NA, lw = 0.45) {
  grid.rect(mm(x), top(y), width = mm(w), height = mm(h), just = c("left", "top"),
            gp = gpar(fill = fill, col = col, lwd = lw))
}

rbox_mm <- function(x, y, w, h, fill, col = NA, lw = 0.50, r = 1.2) {
  n <- max(length(x), length(y), length(w), length(h), length(fill))
  x <- rep_len(x, n); y <- rep_len(y, n); w <- rep_len(w, n); h <- rep_len(h, n)
  fill <- rep_len(fill, n); col <- rep_len(col, n)
  for (i in seq_len(n)) {
    grid.roundrect(mm(x[i]), top(y[i]), width = mm(w[i]), height = mm(h[i]),
                   r = mm(r), just = c("left", "top"),
                   gp = gpar(fill = fill[i], col = col[i], lwd = lw))
  }
}

line_mm <- function(x, y, x2, y2 = y, col = PAL$rule, lw = 0.55, lty = 1) {
  grid.segments(mm(x), top(y), mm(x2), top(y2),
                gp = gpar(col = col, lwd = lw, lty = lty, lineend = "round"))
}

arr_mm <- function(x, y, x2, y2, col = PAL$ink, lw = 0.65, len = 1.1, lty = 1) {
  grid.segments(mm(x), top(y), mm(x2), top(y2),
                arrow = arrow(type = "closed", length = mm(len), angle = 24),
                gp = gpar(col = col, fill = col, lwd = lw, lty = lty, lineend = "round"))
}

dot_mm <- function(x, y, r, fill, col = NA, lw = 0.50) {
  grid.circle(mm(x), top(y), mm(r), gp = gpar(fill = fill, col = col, lwd = lw))
}

diamond_mm <- function(x, y, r, fill, col = NA, lw = 0.65) {
  grid.polygon(mm(rep(x, each = 4) + r * c(-1, 0, 1, 0)),
               top(rep(y, each = 4) + r * c(0, -1, 0, 1)),
               id.lengths = rep(4, length(x)),
               gp = gpar(fill = fill, col = col, lwd = lw))
}

oval_mm <- function(x, y, w, h, fill = NA, col = PAL$ink, lw = 0.45) {
  t <- seq(0, 2 * pi, length.out = 65)
  grid.polygon(mm(x + cos(t) * w / 2), top(y - sin(t) * h / 2),
               gp = gpar(fill = fill, col = col, lwd = lw))
}

cell_blob_mm <- function(x, y, w, h, fill, col, lw = 0.50, phase = 0.4) {
  a <- seq(0, 2 * pi, length.out = 80)
  v <- 1 + 0.12 * cos(3 * a + phase) + 0.06 * cos(5 * a - phase)
  grid.polygon(mm(x + v * w * cos(a) / 2), top(y - v * h * sin(a) / 2),
               gp = gpar(fill = fill, col = col, lwd = lw))
}

# Crisp biological culture dish primitive (vehicle or multi-ligand stimulated)
dish_mm <- function(x, y, w = 13.0, lig_cols = character(0), tint = "cool") {
  sc <- w / 16.0
  fill_b <- if (tint == "warm") "#FDF0EA" else if (tint == "mint") "#EAF8F3" else "#E8F4FA"
  fill_m <- if (tint == "warm") "#FADFD4" else if (tint == "mint") "#D3F0E6" else "#D2E9F5"
  # Base cylinder
  oval_mm(x, y + 2.0 * sc, w, 5.2 * sc, fill_b, PAL$ink, 0.52)
  box_mm(x - w / 2, y, w, 2.0 * sc, fill_b, NA, 0)
  line_mm(x - w / 2, y, x - w / 2, y + 2.0 * sc, PAL$ink, 0.52)
  line_mm(x + w / 2, y, x + w / 2, y + 2.0 * sc, PAL$ink, 0.52)
  # Top rim + media
  oval_mm(x, y, w, 5.2 * sc, "#FBFEFF", PAL$ink, 0.52)
  oval_mm(x, y + 0.45 * sc, w - 0.7 * sc, 3.6 * sc, fill_m, NA, 0)
  # Adherent cells inside dish
  cell_blob_mm(x - 3.0 * sc, y + 0.1 * sc, 3.3 * sc, 1.3 * sc, "#8ED3EB", PAL$pries_dk, 0.42, 0.3)
  cell_blob_mm(x + 2.4 * sc, y - 0.2 * sc, 3.1 * sc, 1.2 * sc, "#8ED3EB", PAL$pries_dk, 0.42, 1.6)
  cell_blob_mm(x - 0.2 * sc, y + 1.1 * sc, 3.0 * sc, 1.15 * sc, "#8ED3EB", PAL$pries_dk, 0.42, 2.8)
  # Ligand molecules floating above/in dish
  n_lig <- length(lig_cols)
  if (n_lig > 0) {
    dx <- if (n_lig == 1) 0 else seq(-3.2, 3.2, length.out = n_lig) * sc
    for (i in seq_len(n_lig)) {
      dot_mm(x + dx[i], y - 2.6 * sc, 0.92 * sc, lig_cols[i], PAL$ink, 0.35)
    }
  }
}

# Crisp vector mini heatmap matrix block (with optional I/E horizontal split)
mini_mat_mm <- function(x, y, w, h, nr, nc, vals, split_row = NULL,
                        col_groups = NULL, border_col = "#4A6070", lw_out = 0.48) {
  cw <- w / nc
  rh <- h / nr
  idx <- 1L
  for (r in seq_len(nr)) {
    for (c in seq_len(nc)) {
      v <- vals[((idx - 1L) %% length(vals)) + 1L]
      box_mm(x + (c - 1) * cw, y + (r - 1) * rh, cw, rh, PAL_MAT[v], PAL$white, 0.22)
      idx <- idx + 1L
    }
  }
  box_mm(x, y, w, h, NA, border_col, lw_out)
  if (!is.null(split_row)) {
    ys <- y + split_row * rh
    line_mm(x - 0.3, ys, x + w + 0.3, ys, PAL$ink, 0.65, lty = 2)
  }
  if (!is.null(col_groups)) {
    # Draw subtle vertical dividers between column groups
    cuts <- cumsum(col_groups)
    for (k in cuts[-length(cuts)]) {
      xc <- x + k * cw
      line_mm(xc, y, xc, y + h, "#3A4E5C", 0.48)
    }
  }
}

# Y-shaped transmembrane receptor glyph (pointing left from membrane)
receptor_left_mm <- function(x_mem, y, s = 1.0, col = PAL$pries_dk, cross = FALSE) {
  # Stem into membrane
  line_mm(x_mem - 2.1 * s, y, x_mem + 0.6 * s, y, col, 1.15)
  # Cup/arms opening left
  line_mm(x_mem - 2.1 * s, y, x_mem - 3.4 * s, y - 1.25 * s, col, 1.15)
  line_mm(x_mem - 2.1 * s, y, x_mem - 3.4 * s, y + 1.25 * s, col, 1.15)
  if (cross) {
    line_mm(x_mem - 4.3 * s, y - 1.8 * s, x_mem - 0.8 * s, y + 1.8 * s, PAL$coral_dk, 1.45)
    line_mm(x_mem - 4.3 * s, y + 1.8 * s, x_mem - 0.8 * s, y - 1.8 * s, PAL$coral_dk, 1.45)
  }
}

fmt_minus <- function(s) gsub("-", "\u2212", s, fixed = TRUE)

map_x <- function(v, limits, x) x[1] + diff(x) * (v - limits[1]) / diff(limits)

axis_mm <- function(x, y, limits, ticks, labels = ticks, size = 6.0) {
  at <- map_x(ticks, limits, x)
  line_mm(x[1], y, x[2], y, PAL$ink, 0.55)
  line_mm(at, y, at, y + 0.8, PAL$ink, 0.50)
  tx(at, y + 2.5, labels, size, PAL$mid, 1, "centre")
}

place_gg <- function(p, x, y, w, h) {
  pushViewport(viewport(x = mm(x), y = top(y), width = mm(w), height = mm(h),
                        just = c("left", "top")))
  on.exit(popViewport())
  grid.draw(ggplotGrob(p + theme(plot.title = element_blank(), plot.subtitle = element_blank())))
}

# Clean SCOP ggplot2 theme for Figure 2 panels
theme_scop <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text                  = element_text(family = "Arial", colour = PAL$ink, size = base_size),
      plot.title            = element_blank(),
      plot.subtitle         = element_blank(),
      panel.background      = element_rect(fill = PAL$white, colour = NA),
      plot.background       = element_rect(fill = PAL$white, colour = NA),
      panel.border          = element_blank(),
      panel.grid            = element_blank(),
      axis.line             = element_line(colour = PAL$ink, linewidth = 0.36, lineend = "square"),
      axis.ticks            = element_line(colour = PAL$ink, linewidth = 0.32),
      axis.ticks.length     = unit(0.80, "mm"),
      axis.text             = element_text(size = 6.5, colour = PAL$ink),
      axis.title            = element_text(size = 7.0, colour = PAL$ink, face = "plain"),
      axis.title.x          = element_text(margin = margin(t = 1.6)),
      axis.title.y          = element_text(margin = margin(r = 1.6)),
      legend.position       = "none",
      legend.background     = element_blank(),
      legend.key            = element_blank(),
      legend.box.background = element_blank(),
      plot.margin           = margin(1.2, 1.8, 1.2, 1.4, unit = "mm")
    )
}

export_plate <- function(out_dir, stem, width_mm, height_mm, draw_fn, font = "Arial") {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  for (fmt in c("pdf", "svg", "png")) {
    path <- file.path(out_dir, paste0(stem, ".", fmt))
    switch(fmt,
      pdf = cairo_pdf(path, width_mm / 25.4, height_mm / 25.4, family = font, bg = "white"),
      svg = svglite::svglite(path, width_mm / 25.4, height_mm / 25.4, bg = "white",
                             system_fonts = list(sans = font)),
      png = ragg::agg_png(path, width = width_mm, height = height_mm, units = "mm",
                          res = 600, background = "white")
    )
    tryCatch({
      grid.newpage()
      pushViewport(viewport(gp = gpar(fontfamily = font)))
      draw_fn()
      popViewport()
    }, finally = dev.off())
  }
  message(sprintf("Exported %s (%d x %d mm) to %s", stem, width_mm, height_mm, out_dir))
}
