# PNAS "medium" (~11 x 11 cm) re-render hook for the Fig 4 / Fig 5 panels (2026-12-23).
#
# PNAS page-limit pass: Figs 4 and 5 print at ~11 x 11 cm instead of full width. Panels are re-authored at
# their final slot size, so native pt == printed pt. The hook is OFF unless PNAS_MEDIUM_DIR is set; with it
# unset every production output is byte-identical. Outputs go ONLY to $PNAS_MEDIUM_DIR (never the canonical
# panel paths).
#
# Usage in a panel script:
#   source(file.path(<figures dir>, "_shared", "pnas_medium.R"))
#   if (pnas_medium_on()) ggsave(pnas_medium_path("fig5_A.png"), p + pnas_medium_theme(), width = .., height = .., dpi = 600)

PNAS_FS      <- 6.0   # tick / legend / body text, printed pt
PNAS_FS_HEAD <- 6.5   # strip and axis titles, printed pt

pnas_medium_on <- function() nzchar(Sys.getenv("PNAS_MEDIUM_DIR"))

pnas_medium_path <- function(name) {
  d <- Sys.getenv("PNAS_MEDIUM_DIR")
  if (!nzchar(d)) stop("pnas_medium_path(): PNAS_MEDIUM_DIR is not set")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, name)
}

# Absolute text sizes for every text element the Fig 4/5 panels set explicitly; line widths thinned to suit
# a ~0.45x canvas. Added LAST so it overrides the production theme.
pnas_medium_theme <- function(fs = PNAS_FS, fs_head = PNAS_FS_HEAD) {
  ggplot2::theme(
    text              = ggplot2::element_text(size = fs),
    axis.text         = ggplot2::element_text(size = fs),
    axis.text.x       = ggplot2::element_text(size = fs),
    axis.text.y       = ggplot2::element_text(size = fs),
    axis.title        = ggplot2::element_text(size = fs_head),
    axis.title.x      = ggplot2::element_text(size = fs_head),
    axis.title.y      = ggplot2::element_text(size = fs_head),
    strip.text        = ggplot2::element_text(size = fs_head, face = "bold", lineheight = 0.9),
    strip.text.x      = ggplot2::element_text(size = fs_head, face = "bold", lineheight = 0.9),
    legend.text       = ggplot2::element_text(size = fs),
    legend.title      = ggplot2::element_text(size = fs),
    legend.key.size   = ggplot2::unit(0.22, "cm"),
    axis.line         = ggplot2::element_line(linewidth = 0.25),
    axis.ticks        = ggplot2::element_line(linewidth = 0.25),
    axis.ticks.length = ggplot2::unit(0.06, "cm"),
    plot.margin       = ggplot2::margin(1, 2, 1, 1)
  )
}

# geom_text / annotate sizes are in mm: printed pt -> ggplot size
pt2mm <- function(pt) pt / ggplot2::.pt

# Shrink a built plot's fixed-size layers for the small canvas: text/label layers to `text_pt` printed pt,
# point sizes and line widths by `point_f` / `line_f`. Raises on a text layer with no fixed size (it would
# silently keep its production size).
pnas_shrink_layers <- function(p, text_pt = PNAS_FS, point_f = 0.55, line_f = 0.6) {
  for (i in seq_along(p$layers)) {
    L <- p$layers[[i]]
    g <- class(L$geom)[1]
    if (g %in% c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel")) {
      if (is.null(L$aes_params$size)) stop("pnas_shrink_layers: text layer ", i, " (", g, ") has no fixed size")
      L$aes_params$size <- pt2mm(text_pt)
    }
    if (g == "GeomPoint" && !is.null(L$aes_params$size)) L$aes_params$size <- L$aes_params$size * point_f
    if (!is.null(L$aes_params$stroke)) L$aes_params$stroke <- L$aes_params$stroke * line_f
    if (!is.null(L$aes_params$linewidth)) L$aes_params$linewidth <- L$aes_params$linewidth * line_f
    p$layers[[i]] <- L
  }
  p
}
