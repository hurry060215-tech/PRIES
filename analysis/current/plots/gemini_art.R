# Ellipses and membrane receptors used by the current vector artwork.

mm <- function(x) grid::unit(x,"mm")

top <- function(x) unit(1,"npc")-mm(x)

line_mm <- function(x, y, x2, y2 = y, col = "#162739", lw = 0.60, lty = 1) {
  grid.segments(mm(x), top(y), mm(x2), top(y2),
                gp = gpar(col = col, lwd = lw, lty = lty, lineend = "round"))
}

oval_mm <- function(x, y, w, h, fill = NA, col = "#162739", lw = 0.48, rot = 0) {
  t <- seq(0, 2 * pi, length.out = 72)
  px <- cos(t) * w / 2
  py <- sin(t) * h / 2
  rad <- rot * pi / 180
  rx <- px * cos(rad) - py * sin(rad)
  ry <- px * sin(rad) + py * cos(rad)
  grid.polygon(mm(x + rx), top(y - ry), gp = gpar(fill = fill, col = col, lwd = lw))
}

receptor_mm <- function(x, y, deg = 180, s = 1.0, col = "#234E82") {
  rad <- deg * pi / 180
  ux <- cos(rad); uy <- -sin(rad)
  vx <- -uy;      vy <- ux
  x0 <- x - 0.45 * s * ux; y0 <- y - 0.45 * s * uy
  x1 <- x + 1.75 * s * ux; y1 <- y + 1.75 * s * uy
  line_mm(x0, y0, x1, y1, col, 1.15)
  for (sgn in c(-1, 1)) {
    xa <- x1 + 1.05 * s * ux + sgn * 0.92 * s * vx
    ya <- y1 + 1.05 * s * uy + sgn * 0.92 * s * vy
    line_mm(x1, y1, xa, ya, col, 1.10)
  }
}
