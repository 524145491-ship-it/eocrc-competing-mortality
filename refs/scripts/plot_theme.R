# ==============================================================================
# Script: plot_theme.R
# Purpose: Publication-grade ggplot2 theme, multi-panel layout composition,
#          and high-resolution export helpers (pure ggplot2 + patchwork).
# ==============================================================================

pub_theme <- function(width_mm = 180, base_size = NULL, base_family = "sans") {
  if (is.null(base_size)) {
    base_size <- if (width_mm >= 160) 8.5 else 7.5
  }
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", size = base_size + 0.8, color = "#111827",
        margin = ggplot2::margin(b = 3, unit = "pt")
      ),
      plot.subtitle = ggplot2::element_text(
        size = base_size - 0.5, color = "#475569",
        margin = ggplot2::margin(b = 5, unit = "pt")
      ),
      axis.title = ggplot2::element_text(face = "bold", size = base_size, color = "#1E293B"),
      axis.text = ggplot2::element_text(size = base_size - 0.8, color = "#334155"),
      axis.line = ggplot2::element_line(linewidth = 0.45, color = "#334155"),
      axis.ticks = ggplot2::element_line(linewidth = 0.40, color = "#334155"),
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 0.6, color = "#1E293B"),
      legend.text = ggplot2::element_text(size = base_size - 0.8, color = "#334155"),
      legend.key.size = grid::unit(3.6, "mm"),
      legend.background = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "#F1F5F9", color = NA),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.6, color = "#1E293B"),
      plot.margin = ggplot2::margin(4, 5, 4, 4, unit = "mm")
    )
}

compose_panels <- function(..., design = NULL, widths = NULL, heights = NULL,
                           guides = NULL, tag_levels = "A",
                           width_mm = 180, height_mm = 150) {
  p <- patchwork::wrap_plots(
    ...,
    design = design,
    widths = widths,
    heights = heights,
    guides = guides
  ) +
    patchwork::plot_annotation(tag_levels = tag_levels) &
    ggplot2::theme(
      plot.tag = ggplot2::element_text(face = "bold", size = 10, color = "#111827")
    )
  p
}

save_figure <- function(plot, path, width_mm = 180, height_mm = 150, dpi = 300) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(
    filename = path,
    plot = plot,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = dpi,
    bg = "white"
  )
  invisible(path)
}
