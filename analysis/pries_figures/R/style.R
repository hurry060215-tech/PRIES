if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(ggplot2); library(grid)})
OUT_ROOT <- normalizePath("..", winslash="/")
B_DIR    <- normalizePath("source_data", winslash="/")
formats  <- if ("--proof" %in% commandArgs(TRUE)) "pdf" else c("pdf","svg","png")
set.seed(42)
mm <- function(x) unit(x, "mm")

# Print palette: light fills, higher-contrast outlines, ink over all score cells.
ink <- "#172B39"
mid <- "#475D6D"
rule_c <- "#D6E4EB"
white <- "#FFFFFF"
g_dk <- "#758898"
g_md <- "#A7B8C5"
g_lt <- "#D8E2E9"
g_pale <- "#F0F5F8"
c_picn   <- "#41AED5"
c_picn_d <- "#127CA9"
c_picn_l <- "#B4E3F4"
c_indigo <- "#8794D9"
c_sage   <- "#60C4AA"
c_ochre  <- "#F2B755"
c_mauve  <- "#CD94C4"
c_clay   <- "#F18B78"
c_clay_d <- "#BF5245"
c_clay_l <- "#FFD6CD"

# Aliases for seamless compatibility across panels1-4.R & S1-S5.R
f1_coral <- c_clay
f1_peach <- c_clay_l
f1_sage  <- c_sage
f1_gold  <- c_ochre
f1_plum  <- c_mauve

f2_navy  <- c_indigo
f2_mint  <- c_sage
f2_peach <- c_mauve
f2_red   <- c_clay
f2_lav   <- c_ochre

f3_rose  <- c_clay
f3_peri  <- c_indigo
f3_aqua  <- c_sage
f3_gold  <- c_ochre
f3_lav   <- c_mauve

f4_emr   <- c_sage
f4_mint  <- "#C5DFD9"
f4_warn  <- c_clay
f4_gold  <- c_ochre
f4_ind   <- c_indigo

# Shared effect palette, unchanged zero and signed limits.
pal_f1_div <- c("#459CCB","#9DD6ED","#FBFCFD","#FFC4AB","#EC776B")
pal_seq_blue <- c("#F1F6FA","#D5F0F8","#B2E4F4","#8CD6EB","#5FC0E0")
pal_seq_sage <- c("#F2F6F6","#D6F2EE","#B2E8DD","#90DDCD","#64CDB7")
pal_seq_clay <- c("#FFFAF5","#FFE7D4","#FFD4BC","#FFB69C","#F68D76")
pal_f2_sq <- pal_seq_blue
pal_f2_dot <- c("#F8E3C0","#B9E8EA","#66C0D8","#1484B2")
pal_f3_sq <- pal_seq_blue
pal_f3_jade <- pal_seq_sage

# --- Crisp 7.5pt Nature / SCOP Open-Axis Theme ---
theme_nature <- function(base_size = 7.6) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text                  = element_text(family = "Arial", colour = ink, size = base_size),
      plot.title            = element_text(family = "Arial", colour = ink, size = base_size + 0.3,
                                           face = "bold", hjust = 0, margin = margin(b = 1.6)),
      panel.background      = element_rect(fill = white, colour = NA),
      plot.background       = element_rect(fill = NA, colour = NA),
      panel.border          = element_blank(),
      panel.grid            = element_blank(),
      axis.line             = element_line(colour = ink, linewidth = 0.30, lineend = "square"),
      axis.ticks            = element_line(colour = ink, linewidth = 0.32),
      axis.ticks.length     = unit(0.75, "mm"),
      axis.text             = element_text(size = max(6.8, base_size - 0.35), colour = ink),
      axis.title            = element_text(size = base_size - 0.1, colour = ink, face = "plain"),
      axis.title.x          = element_text(margin = margin(t = 1.6)),
      axis.title.y          = element_text(margin = margin(r = 1.6)),
      legend.position       = "none",
      legend.background     = element_blank(),
      legend.key            = element_blank(),
      legend.box.background = element_blank(),
      legend.key.size       = unit(2.1, "mm"),
      legend.text           = element_text(size = max(6.8, base_size - 0.5), colour = ink),
      legend.title          = element_text(size = max(6.8, base_size - 0.5), colour = ink, face = "bold"),
      strip.background      = element_blank(),
      strip.text            = element_text(size = base_size - 0.2, colour = ink, face = "bold", margin = margin(b = 1.0)),
      plot.margin           = margin(0.8, 1.5, 0.8, 0.8)
    )
}

width_mm <- 178
H <- 168

gp <- function(...) gpar(fontfamily = "Arial", ...)

tx <- function(x, y, t, sz = 7.1, col = ink, b = FALSE, ha = "left", va = "centre") {
  grid.text(t, mm(x), mm(H - y), just = c(ha, va),
            gp = gp(col = col, fontsize = sz, fontface = if (b) "bold" else "plain"))
}

ln <- function(x, y, xx, yy, c = ink, l = 0.45, d = 1) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)), gp = gp(col = c, lwd = l, lty = d, lineend = "round"))
}

arr <- function(x, y, xx, yy, c = ink, l = 0.62) {
  grid.lines(mm(c(x, xx)), mm(H - c(y, yy)),
             arrow = arrow(type = "closed", length = mm(1.0)),
             gp = gp(col = c, fill = c, lwd = l))
}

rect_g <- function(x, y, w, h, fill = NA, stroke = NA, l = 0.42) {
  grid.rect(mm(x + w / 2), mm(H - y - h / 2), mm(w), mm(h), gp = gp(fill = fill, col = stroke, lwd = l))
}

rrect_g <- function(x, y, w, h, r = 1.2, fill = NA, stroke = NA, l = 0.42) {
  grid.roundrect(mm(x + w / 2), mm(H - y - h / 2), mm(w), mm(h), r = mm(r),
                 gp = gp(fill = fill, col = stroke, lwd = l))
}

oval <- function(x, y, w, h, fill = NA, stroke = ink, l = 0.42) {
  t <- seq(0, 2 * pi, length.out = 65)
  grid.polygon(mm(x + cos(t) * w / 2), mm(H - y + sin(t) * h / 2),
               gp = gp(fill = fill, col = stroke, lwd = l))
}

plab <- function(x, y, letter) {
  tx(x, y, letter, 10.0, ink, TRUE, "left", "top")
}

plotat <- function(x, y, w, h, p) {
  pushViewport(viewport(x = mm(x), y = mm(H - y), width = mm(w), height = mm(h), just = c("left", "top")))
  grid.draw(ggplotGrob(p))
  popViewport()
}

savefig <- function(i, height, draw) {
  H <<- height
  for (ext in formats) {
    f <- file.path(OUT_ROOT, "figures", paste0("Figure", i, ".", ext))
    switch(
      ext,
      pdf = cairo_pdf(f, width = width_mm / 25.4, height = H / 25.4, family = "Arial"),
      svg = svglite::svglite(f, width = width_mm / 25.4, height = H / 25.4, system_fonts = list(sans = "Arial")),
      png = ragg::agg_png(f, width = width_mm, height = H, units = "mm", res = 600, background = "white")
    )
    tryCatch({ set.seed(42); grid.newpage(); draw() }, finally = dev.off())
  }
  cat("Saved PRIES Figure", i, sprintf("(%dx%d mm)\n", width_mm, H))
}

savefig_supp <- function(i, height, draw) {
  H <<- height
  for (ext in formats) {
    f <- file.path(OUT_ROOT, "figures", paste0("FigureS", i, ".", ext))
    switch(
      ext,
      pdf = cairo_pdf(f, width = width_mm / 25.4, height = H / 25.4, family = "Arial"),
      svg = svglite::svglite(f, width = width_mm / 25.4, height = H / 25.4, system_fonts = list(sans = "Arial")),
      png = ragg::agg_png(f, width = width_mm, height = H, units = "mm", res = 600, background = "white")
    )
    tryCatch({ set.seed(42); grid.newpage(); draw() }, finally = dev.off())
  }
  cat("Saved PRIES Supplementary Figure S", i, sprintf(" (%dx%d mm)\n", width_mm, H), sep = "")
}

tab       <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
evidence  <- reference <- function(f) tab(file.path(B_DIR, f))

unit_offset <- function(ids, spread = 0.14) {
  k <- match(ids, sort(unique(ids)))
  n <- length(unique(ids))
  if (n == 1) return(k * 0)
  spread * (2 * (k - 1) / (n - 1) - 1)
}
