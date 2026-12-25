#' Run Interactive Stacked DiD Example
#'
#' Launches a Shiny app that provides an interactive demonstration of
#' stacked difference-in-differences estimation, showing problems,
#' decompositions, and solutions using simple weights.
#'
#' @return No return value, launches a Shiny app
#' @export
#' @examples
#' \dontrun{
#' runInteractiveExample()
#' }
runInteractiveExample <- function() {
  appDir <- system.file("shiny-examples", "stacked-app", package = "stacked")
  if (appDir == "") {
    stop("Could not find example directory. Try re-installing `stacked`.", call. = FALSE)
  }

  shiny::runApp(appDir, display.mode = "normal")
}
