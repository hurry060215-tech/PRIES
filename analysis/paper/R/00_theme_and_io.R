# ==============================================================================
# 00_theme_and_io.R
# ==============================================================================

if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(scales)
})

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(dirname(sub("^--file=", "", file_arg[1])), winslash = "/"))
  }
  normalizePath("scripts", winslash = "/", mustWork = FALSE)
}

SCRIPT_DIR <- get_script_dir()
DATA_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", "data"), winslash="/", mustWork=TRUE)
ART_DIR <- SCRIPT_DIR
args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=1L) stop("Usage: Rscript --vanilla analysis/paper/R/render.R NEW_DIRECTORY")
if (file.exists(args[1])) stop("Output directory must be new")
if (!dir.create(args[1], recursive=TRUE)) stop("Cannot create output directory")
OUT_DIR <- normalizePath(args[1],winslash="/",mustWork=TRUE)
RENDER_TMP <- tempfile("pries-")
dir.create(RENDER_TMP)
read_panel_tsv <- function(filename, required_cols = NULL) {
  fpath <- file.path(DATA_DIR, filename)
  if (!file.exists(fpath)) {
    stop(sprintf("Required read-only source TSV missing: %s", fpath), call. = FALSE)
  }
  df <- read.delim(fpath, check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(df) == 0) stop(sprintf("Source TSV is empty: %s", fpath), call. = FALSE)
  if (!is.null(required_cols)) {
    missing_cols <- setdiff(required_cols, names(df))
    if (length(missing_cols) > 0) {
      stop(sprintf("Source TSV %s missing columns: %s",
                   filename, paste(missing_cols, collapse = ", ")), call. = FALSE)
    }
  }
  df
}

# --- Luminous Low-Saturation SCOP-Inspired Pastel-Jewel Palette ---------------
PAL <- list(
  ink       = "#1C303E",
  mid       = "#566B7A",
  muted     = "#8A9BA8",
  rule      = "#E1EAEF",
  bg_tint   = "#F2F9FC",
  white     = "#FFFFFF",

  # Luminous low-saturation algorithm colors (bright, airy, never muddy)
  pries       = "#4BB4DB",  pries_dk    = "#1A82AE",  pries_lt    = "#C9ECF8",
  ols         = "#8F9CE4",  ols_dk      = "#5C6BC0",  ols_lt      = "#E2E6FA",
  nnls        = "#66CCB2",  nnls_dk     = "#2F9E83",  nnls_lt     = "#D3F3EA",
  lasso       = "#F5BC62",  lasso_dk    = "#C98926",  lasso_lt    = "#FCECC9",
  enet        = "#D59BCE",  enet_dk     = "#A1629A",  enet_lt     = "#F4E2F1",
  indep_nn    = "#F3917F",  indep_nn_dk = "#C95D4B",  indep_nn_lt = "#FDE0DA",
  indep       = "#B0C0CC",  indep_dk    = "#6D8292",  indep_lt    = "#E8EFF4",
  nichenet    = "#9AA8B5",  nichenet_dk = "#63727F",
  fixed       = "#39A69E",  fixed_dk    = "#1F7972",  fixed_lt    = "#CEEFE9",
  zero        = "#E3ECF2",  zero_dk     = "#7E91A0",
  cytosig     = "#EB7E6A",  cytosig_dk  = "#C04E3A",

  # Stimuli (bright ocean-sky vs warm apricot-coral)
  il13        = "#459CCB",  il13_dk     = "#1D719E",  il13_lt     = "#CBE8F6",
  il17        = "#F09F56",  il17_dk     = "#C47024",  il17_lt     = "#FCE3CA",

  # Status & diagnostic accents
  loss        = "#E06354",  loss_dk     = "#B53D2F",  loss_lt     = "#FBD8D3",
  unchanged   = "#8FA3B2",
  outside     = "#D4E4EE",
  within      = "#4BB4DB"
)

# Diverging bright pastel palette for gene-expression heatmap (Fig 1b)
PAL_DIV <- c("#459CCB", "#9DD6ED", "#FBFCFD", "#FFC4AB", "#EC776B")

METHOD_SPEC <- data.frame(
  display = c(
    "Zero change", "Fixed reference",
    "PRIES", "Joint OLS", "NNLS+L2", "LASSO", "Elastic Net",
    "Independent (NN)", "Independent", "NicheNet v2",
    "CytoSig (z)", "Lignature (Pearson)", "Lignature (lasso)", "Lignature (ridge)"
  ),
  col = c(
    "#9EB0BD", PAL$fixed,
    PAL$pries, PAL$ols, PAL$nnls, PAL$lasso, PAL$enet,
    PAL$indep_nn, PAL$indep, PAL$nichenet,
    PAL$cytosig, "#6BA3BE", "#8CB9CF", "#AECEDD"
  ),
  bar_fill = c(
    PAL$zero, PAL$fixed,
    PAL$pries, PAL$ols, PAL$nnls, PAL$lasso, PAL$enet,
    PAL$indep_nn, PAL$indep, PAL$nichenet,
    PAL$cytosig, "#6BA3BE", "#8CB9CF", "#AECEDD"
  ),
  shape = c(16, 18, 16, 15, 18, 17, 17, 16, 15, 18, 18, 16, 15, 17),
  stringsAsFactors = FALSE
)

method_col      <- setNames(METHOD_SPEC$col,      METHOD_SPEC$display)
method_bar_fill <- setNames(METHOD_SPEC$bar_fill, METHOD_SPEC$display)
method_shape    <- setNames(METHOD_SPEC$shape,    METHOD_SPEC$display)

# --- Clean SCOP / Nature Open-Axis Theme (Zero Borders, Zero Subtitles) ------
theme_pries <- function(base_size = 7.6) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text                  = element_text(family = "Arial", colour = PAL$ink, size = base_size),
      plot.title            = element_text(family = "Arial", colour = PAL$ink,
                                           size = 8.0, face = "bold", hjust = 0,
                                           margin = margin(b = 2.0)),
      plot.subtitle         = element_blank(),
      panel.background      = element_rect(fill = PAL$white, colour = NA),
      plot.background       = element_rect(fill = PAL$white, colour = NA),
      panel.border          = element_blank(),
      panel.grid            = element_blank(),
      axis.line             = element_line(colour = PAL$ink, linewidth = 0.34, lineend = "square"),
      axis.ticks            = element_line(colour = PAL$ink, linewidth = 0.30),
      axis.ticks.length     = unit(0.80, "mm"),
      axis.text             = element_text(size = 6.8, colour = PAL$ink),
      axis.title            = element_text(size = 7.2, colour = PAL$ink, face = "plain"),
      axis.title.x          = element_text(margin = margin(t = 1.6)),
      axis.title.y          = element_text(margin = margin(r = 1.6)),
      legend.position       = "none",
      legend.background     = element_blank(),
      legend.key            = element_blank(),
      legend.box.background = element_blank(),
      legend.text           = element_text(size = 6.4, colour = PAL$ink),
      legend.title          = element_blank(),
      strip.background      = element_blank(),
      strip.text            = element_text(size = 7.1, colour = PAL$ink, face = "bold",
                                           hjust = 0, margin = margin(b = 1.2)),
      plot.tag.position     = "topleft",
      plot.tag.location     = "margin",
      plot.tag              = element_text(family = "Arial", size = 10.5, face = "bold", colour = "#111D27", hjust = 0.25, vjust = 0.65),
      plot.margin           = margin(1.4, 2.0, 1.4, 1.6, unit = "mm")
    )
}

fmt_minus <- function(s) gsub("-", "\u2212", s, fixed = TRUE)

det_offset <- function(y_vals, width = 0.16) {
  n <- length(y_vals)
  if (n <= 1) return(rep(0, n))
  ord <- order(y_vals)
  ranks <- seq_len(n)
  pattern <- ifelse(ranks %% 2 == 1, 1, -1) * ((ranks - 1) %% 5) / 4
  out <- numeric(n)
  out[ord] <- pattern * width
  out
}

# Build a smooth one-sided density polygon (half-violin) for SCOP raincloud plots
half_violin_df <- function(vals, x0, side = 1, max_w = 0.28, n = 80) {
  vals <- vals[is.finite(vals)]
  if (length(vals) < 3) return(data.frame(x = numeric(0), y = numeric(0)))
  d <- density(vals, n = n, from = min(vals), to = max(vals))
  w <- d$y / max(d$y) * max_w
  data.frame(
    x = c(x0, x0 + side * w, x0),
    y = c(d$x[1], d$x, d$x[length(d$x)])
  )
}

tag_panel <- function(p, label) {
  if (inherits(p, "patchwork")) {
    p[[1]] <- p[[1]] + labs(tag = label)
    return(p)
  }
  p + labs(tag = label)
}

# --- Multi-Format Vector + 600 dpi PNG Exporter -------------------------------
export_figure <- function(plot_obj, stem, width_mm = 178, height_mm = 165) {
  pdf_path <- file.path(OUT_DIR, paste0(stem, ".pdf"))
  svg_path <- file.path(OUT_DIR, paste0(stem, ".svg"))
  png_path <- file.path(OUT_DIR, paste0(stem, ".png"))

  # Preserve axes, guides and experimental condition identifiers, omit redundant headings.
  plot_obj <- plot_obj & theme(plot.title=element_blank(),plot.subtitle=element_blank())
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4

  cairo_pdf(pdf_path, width = w_in, height = h_in, family = "Arial", bg = "white")
  tryCatch({ print(plot_obj) }, finally = dev.off())

  svglite::svglite(svg_path, width = w_in, height = h_in, bg = "white",
                   system_fonts = list(sans = "Arial"))
  tryCatch({ print(plot_obj) }, finally = dev.off())

  ragg::agg_png(png_path, width = width_mm, height = height_mm, units = "mm",
                res = 600, background = "white")
  tryCatch({ print(plot_obj) }, finally = dev.off())

  cat(sprintf("Exported %s (%d x %d mm)\n", stem, width_mm, height_mm))
  invisible(list(pdf = pdf_path, svg = svg_path, png = png_path))
}
