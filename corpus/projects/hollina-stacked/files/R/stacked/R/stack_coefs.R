#' Extract Event Study Coefficients from a Model
#'
#' Extracts the event study coefficients, standard errors, and confidence
#' intervals from a stacked difference-in-differences regression model.
#' This is useful for custom plotting or for combining results from
#' multiple models.
#'
#' @param model A model object from \code{\link{stackreg}} or a \pkg{fixest}
#'   model estimated on stacked data.
#' @param conf_level Numeric. Confidence level for intervals. Default is 0.95.
#'
#' @return A \code{data.table} with columns:
#'   \describe{
#'     \item{event_time}{Integer. The event time period.}
#'     \item{estimate}{Numeric. The point estimate.}
#'     \item{se}{Numeric. The standard error.}
#'     \item{ci_lower}{Numeric. Lower bound of the confidence interval.}
#'     \item{ci_upper}{Numeric. Upper bound of the confidence interval.}
#'   }
#'   The reference period is included with \code{estimate = 0} and
#'   \code{se = NA}. The data.table also has a \code{ref_period} attribute
#'   indicating which event time is the reference.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#'
#' # Create example data
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   outcome = rnorm(200)
#' )
#'
#' # Build stack and fit model
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#' model <- stackreg(stack, "outcome", cluster_var = "state")
#'
#' # Extract coefficients
#' coefs <- stack_coefs(model)
#' print(coefs)
#'
#' # Use for custom plotting
#' library(ggplot2)
#' ggplot(coefs, aes(x = event_time, y = estimate)) +
#'   geom_point() +
#'   geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2)
#' }
#'
#' @seealso \code{\link{stackreg}} for fitting the regression model,
#'   \code{\link{stack_plot}} for single-model plots,
#'   \code{\link{stack_plot_compare}} for comparing multiple models.
#'
#' @export
stack_coefs <- function(model, conf_level = 0.95) {

  # Per-timing-group objects: rbind of per-cohort coefficients with
  # sub_exp and cohort-weight columns
  if (inherits(model, "stackreg_groups")) {
    return(.stack_coefs_groups(model, conf_level = conf_level))
  }

  if (!inherits(model, c("fixest", "lm"))) {
    stop("'model' must be a fixest or lm object", call. = FALSE)
  }

  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1", call. = FALSE)
  }

  # Use internal extraction function
  coef_data <- .extract_event_coefs(model, conf_level)

  if (is.null(coef_data) || nrow(coef_data) == 0) {
    stop("Could not extract event study coefficients from model. ",
         "Ensure the model was fit with treat * i(event_time, ...) specification.",
         call. = FALSE)
  }

  # Add reference period row
  ref_period <- attr(coef_data, "ref_period")
  if (!is.null(ref_period) && !(ref_period %in% coef_data$event_time)) {
    ref_row <- data.table::data.table(
      event_time = ref_period,
      estimate = 0,
      se = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_
    )
    coef_data <- data.table::rbindlist(list(coef_data, ref_row))
    data.table::setorder(coef_data, event_time)
  }

  # Preserve ref_period attribute
  attr(coef_data, "ref_period") <- ref_period

  return(coef_data)
}
