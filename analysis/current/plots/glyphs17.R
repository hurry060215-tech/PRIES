# Culture and molecular glyphs adapted from the Antigravity artwork.
g17_mat_pal <- c("#2374AB", "#7EC5E4", "#F8FAFC", "#F6B497", "#D95648")

# Consistent generic molecular signal glyphs:
#   id = 1: cerulean sphere   | id = 2: apricot triangle
#   id = 3: mint diamond      | id = 4: lilac hexagon/square (optional prior)
g17_signal <- function(x, y, id = 1L, s = 1.0, crossed = FALSE) {
  if (id == 1L) {
    dot_mm(x, y, 1.38 * s, alpha(blue, 0.22), NA, 0)
    dot_mm(x, y, 1.02 * s, blue, navy, 0.50)
    dot_mm(x - 0.30 * s, y - 0.30 * s, 0.28 * s, alpha("white", 0.85), NA, 0)
  } else if (id == 2L) {
    r <- 1.25 * s
    poly(x + r * c(0, 1.02, -1.02), y + r * c(-1.05, 0.82, 0.82), orange, tawny, 0.52)
  } else if (id == 3L) {
    r <- 1.22 * s
    poly(x + r * c(-1, 0, 1, 0), y + r * c(0, -1, 0, 1), mint, sea, 0.52)
  } else {
    r <- 1.05 * s
    a <- seq(0, 2 * pi, length.out = 7)[-7] + pi / 6
    poly(x + r * cos(a), y + r * sin(a), lilac, purple, 0.50)
  }
  if (crossed) {
    c_r <- 1.48 * s
    ln(x - c_r, y - c_r, x + c_r, y + c_r, red, 1.25)
    ln(x - c_r, y + c_r, x + c_r, y - c_r, red, 1.25)
  }
}

# Crisp culture dish with optional background ghost dish (multiple experiments)
g17_dish <- function(x, y, w = 11.4, sig_ids = integer(0), tint_hex = "#EAF3F9",
                     med_hex = "#D5E8F4", stacked = FALSE, cross_first = FALSE) {
  sc <- w / 15.0
  # Optional faint offset replicate dish behind to convey multiple experiments
  if (stacked) {
    ox <- x + 2.0 * sc; oy <- y - 1.4 * sc
    oval(ox, oy + 1.8 * sc, w * 0.94, 4.4 * sc, alpha(tint_hex, 0.55), alpha(faint, 0.70), 0.38)
    oval(ox, oy,            w * 0.94, 4.4 * sc, alpha("#FFFFFF", 0.72), alpha(faint, 0.78), 0.38)
  }
  # Front dish body
  oval(x, y + 1.9 * sc, w, 4.7 * sc, tint_hex, subink, 0.52)
  rect(x - w / 2, y, w, 1.9 * sc, tint_hex)
  ln(x - w / 2, y, x - w / 2, y + 1.9 * sc, subink, 0.52)
  ln(x + w / 2, y, x + w / 2, y + 1.9 * sc, subink, 0.52)
  oval(x, y, w, 4.7 * sc, "#FEFFFF", ink, 0.55)
  oval(x, y + 0.35 * sc, w - 0.8 * sc, 3.3 * sc, med_hex, "#A9C4D1", 0.32)
  # Generic adherent receiver cells inside dish
  for (p in list(c(-2.7, -0.1, 14), c(2.4, 0.2, -12), c(-0.1, 0.9, 5))) {
    oval(x + p[1] * sc, y + p[2] * sc, 3.0 * sc, 1.15 * sc, "#8ED0CC", "#2C7B85", 0.36, rot = p[3])
  }
  # Floating generic ligand glyphs
  n <- length(sig_ids)
  if (n > 0L) {
    dx <- if (n == 1L) 0 else seq(-2.7, 2.7, length.out = n) * sc
    for (i in seq_len(n)) {
      g17_signal(x + dx[i], y - 3.0 * sc, sig_ids[i], s = 0.86 * sc,
                 crossed = (cross_first && i == 1L))
    }
  }
}

# Schematic crisp unboxed matrix (white inner grid, hairline outer frame)
g17_matrix <- function(x, y, w, h, nr, nc, vals, split_row = NULL,
                       col_groups = NULL, border = "#3A5263", lw_out = 0.55,
                       pal = g17_mat_pal) {
  cw <- w / nc; rh <- h / nr
  idx <- 1L
  for (r in seq_len(nr)) {
    for (c in seq_len(nc)) {
      v <- vals[((idx - 1L) %% length(vals)) + 1L]
      rect(x + (c - 1) * cw, y + (r - 1) * rh, cw, rh, pal[v], "white", 0.24)
      idx <- idx + 1L
    }
  }
  rect(x, y, w, h, NA, border, lw_out)
  if (!is.null(split_row)) {
    ys <- y + split_row * rh
    ln(x - 0.4, ys, x + w + 0.4, ys, ink, 0.65, lt = 2)
  }
  if (!is.null(col_groups)) {
    for (k in cumsum(col_groups)[-length(col_groups)]) {
      ln(x + k * cw, y, x + k * cw, y + h, "#3A5263", 0.48)
    }
  }
}

# Generic expressive biological receiver cell (no ASMC label, works for any cell)
g17_receiver_cell <- function(cx, cy, s = 0.86) {
  t <- seq(-pi, pi, length.out = 200)
  u <- cos(t); v <- sin(t)
  xx <- (12.2 * u + 0.45 * sin(4 * t)) * s
  yy <- (-1.6 * u + v * (7.2 + 1.8 * (1 - u^2) + 0.45 * cos(3 * t)) + 0.6 * sin(5 * t)) * s
  # Soft luminous outer halo + refined membrane contour + inner sheen
  poly(cx + xx * 1.09, cy + yy * 1.10, "#E9F6F4")
  poly(cx + xx,        cy + yy,        "#DFF4F1", "#207D82", 0.85)
  poly(cx + xx * 0.94, cy + yy * 0.92, "#EEF9F8", "#7FBBC0", 0.38)
  # Nucleus + inner nuclear membrane + nucleolus + chromatin wave
  oval(cx - 1.2 * s, cy + 0.3 * s, 9.0 * s, 6.8 * s, "#D1D4F4", purple, 0.65, rot = 12)
  oval(cx - 1.2 * s, cy + 0.3 * s, 8.1 * s, 5.9 * s, "#E0E3F8", "#A7ACE2", 0.38, rot = 12)
  oval(cx - 2.9 * s, cy + 0.8 * s, 2.0 * s, 1.8 * s, purple)
  tt <- seq(0, 2 * pi, length.out = 72)
  path(cx + s * (-0.7 + 1.9 * cos(tt) + 0.42 * sin(5 * tt)),
       cy + s * ( 0.1 + 1.3 * sin(tt) + 0.42 * cos(6 * tt)),
       alpha(purple, 0.55), 0.58)
  # Intracellular mRNA transcripts flowing rightward toward expression trace
  for (i in 0:2) {
    xr <- seq(0, 4.4 - 0.35 * i, length.out = 52)
    x1 <- cx + (4.2 + xr - 0.35 * i) * s
    y1 <- cy + s * (-2.2 + i * 2.2 - 0.25 * xr - 0.45 * sin(xr * 2.2))
    path(x1, y1, navy, 0.72)
    id <- seq(5, 48, by = 9)
    ln(x1[id], y1[id], x1[id] + 0.12 * s, y1[id] + 0.50 * s,
       if (i == 1) orange else mint, 0.65)
  }
  # Transmembrane Y-receptors along top/left rim bound by generic signals 1 & 2
  r1x <- cx - 5.2 * s; r1y <- cy - 6.8 * s
  r2x <- cx + 3.2 * s; r2y <- cy - 7.8 * s
  g1$receptor_mm(r1x, r1y, deg = 102, s = 0.82 * s, col = navy)
  g1$receptor_mm(r2x, r2y, deg =  82, s = 0.82 * s, col = tawny)
  g17_signal(r1x - 0.65 * s, r1y - 2.9 * s, id = 1L, s = 0.90 * s)
  g17_signal(r2x + 0.40 * s, r2y - 3.0 * s, id = 2L, s = 0.90 * s)
}

# Zero-centered balance fulcrum beneath deviation matrix R
