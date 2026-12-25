# Shared plot styling: the house figure conventions.
#
# One highlight color for the preferred (corrective / Q-weighted / treated)
# series, grey for the comparison series, black borders on fillable point
# shapes, theme_classic. Roboto is used when the system has it (detected via
# the OPTIONAL systemfonts package); nothing is ever required -- with no
# systemfonts or no Roboto the device default family is used.

.stacked_highlight <- "#E64173"   # corrective / primary series
.stacked_grey_fill <- "grey60"    # comparison series fill
.stacked_grey_line <- "grey55"    # comparison series lines / CIs

#' Font family for plots.
#'
#' Returns "Roboto" only when it is BOTH installed on the system (detected via
#' the optional systemfonts package) AND the current graphics device is one
#' that can render system fonts (quartz, RStudio, ragg, cairo, svglite). The
#' base pdf()/postscript() devices cannot, so they -- and any unknown device,
#' including the null device -- fall back to the default family. Users can
#' force a family (or "" for the default) with options(stacked.font = ...).
#' @noRd
.stacked_font <- function() {
  opt <- getOption("stacked.font")
  if (!is.null(opt)) return(opt)
  dev <- names(grDevices::dev.cur())
  ok_dev <- c("quartz", "quartz_off_screen", "RStudioGD",
              "agg_png", "agg_jpeg", "agg_tiff", "agg_capture",
              "cairo_pdf", "cairo_ps", "svglite", "X11cairo")
  if (!dev %in% ok_dev) return("")
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    ok <- tryCatch("Roboto" %in% systemfonts::system_fonts()$family,
                   error = function(e) FALSE)
    if (isTRUE(ok)) return("Roboto")
  }
  ""
}

#' House ggplot2 theme: theme_classic, black axes, optional Roboto
#' @noRd
.stacked_theme <- function() {
  ggplot2::theme_classic(base_family = .stacked_font()) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(color = "black"),
      axis.ticks = ggplot2::element_line(color = "black")
    )
}
