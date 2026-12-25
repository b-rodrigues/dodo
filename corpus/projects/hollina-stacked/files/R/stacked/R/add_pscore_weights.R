#' Add Propensity Score Weights to Stacked Data
#'
#' Incorporates user-supplied propensity scores into the Q-weight calculations,
#' following the methodology in Appendix A4 of the Stacked DID paper. This
#' function creates adjusted Q-weights that combine inverse propensity weighting
#' with the standard Q-weight formula.
#'
#' @param stack_data A data.table created by \code{\link{build_stack}}.
#' @param pscore_var Character. Name of the column containing estimated
#'   propensity scores (probability of treatment). Values must be strictly
#'   between 0 and 1. The function will error if any values are at the
#'   boundaries (0 or 1); users should apply their own trimming before calling
#'   this function.
#' @param weight_var Character or NULL. Name of the column containing survey
#'   sampling weights for micro-data applications. Default is NULL.
#' @param data_type Character. Structure of the input data:
#'   \code{"panel"} (default) for longitudinal data where the same units are
#'   observed at multiple time points. Q-weights do not require event-time
#'   level adjustment.
#'   \code{"repeated_cross_section"} for data where different observations are
#'   sampled at each time period. Q-weights include event-time level adjustment.
#' @param output_col Character. Name of the new column to create for the
#'   propensity-score-adjusted Q-weights. Default is \code{"q_weight_ps"}.
#'
#' @return The input data.table with a new column (named by \code{output_col})
#'
#'   containing the propensity-score-adjusted Q-weights. The function computes
#'   new Q-weights using IPW-weighted counts from the current data, so if the
#'   user has trimmed rows since calling \code{build_stack()}, the new weights
#'   will correctly reflect the trimmed sample. The original \code{q_weight}
#'   column is preserved but may no longer be valid for the trimmed data.
#'
#' @details
#' The propensity score weighting procedure follows these steps:
#'
#' \strong{Step 1: Inverse Propensity Weights (IPW)}
#'
#' For each observation, compute the inverse propensity weight:
#' \itemize{
#'   \item Treated units: \eqn{w_{ATT} = 1}
#'   \item Control units: \eqn{w_{ATT} = p / (1 - p)}
#' }
#' where \eqn{p} is the propensity score.
#'
#' \strong{Step 2: Weighted Sample Sizes}
#'
#' Use the IPW weights to compute effective (propensity-weighted) sample sizes
#' at the stack level, sub-experiment level, and sub-experiment x event-time
#' level.
#'
#' \strong{Step 3: Q-Weights Using Weighted Counts}
#'
#' Apply the same Q-weight formula structure as in \code{\link{build_stack}},
#' but using the propensity-weighted counts instead of raw counts.
#'
#' \strong{Step 4: Final Weight}
#'
#' The final weight combines the IPW weight with the propensity-adjusted
#' Q-weight:
#' \deqn{w_{final} = w_{ATT} \times Q^{w_{ATT}}}
#'
#' \strong{Important: User-Applied Trimming}
#'
#' This function requires propensity scores to be strictly between 0 and 1.
#' Users should apply their own trimming rules \emph{before} calling this
#' function. A typical workflow is:
#' \preformatted{
#' # After estimating propensity scores
#' stack <- stack[phat > 0.01 & phat < 0.99]  # User's choice of bounds
#' stack <- add_pscore_weights(stack, "phat")
#' }
#' This approach gives users full control over the trimming strategy and
#' ensures the Q-weights are correctly recomputed for the trimmed sample.
#'
#' \strong{Propensity Score Estimation}
#'

#' Users should estimate propensity scores externally before calling this
#' function. A common approach is to fit separate logistic regressions within
#' each sub-experiment x event-time cell:
#' \preformatted{
#' stack[, phat := {
#'   fit <- glm(treat ~ x1 + x2, family = binomial, data = .SD)
#'   predict(fit, type = "response")
#' }, by = .(sub_exp, event_time)]
#' }
#'
#' Alternatively, users may pool across cells or use more sophisticated methods
#' (e.g., LASSO, random forests) depending on the application.
#'
#' @section Why Use Propensity Score Weights?:
#' Standard Q-weights ensure proper aggregation across sub-experiments but do
#' not address potential selection bias when treated and control units differ
#' systematically on observed covariates. Propensity score weighting can:
#' \itemize{
#'   \item Improve covariate balance between treated and control groups
#'   \item Reduce sensitivity to model specification
#'   \item Target specific causal estimands (ATT via these weights)
#' }
#'
#' @examples
#' library(data.table)
#'
#' # Create example panel data with a covariate
#' set.seed(123)
#' dt <- data.table(
#'   state = rep(1:20, each = 10),
#'   year = rep(2010:2019, 20),
#'   adopt_year = rep(c(2015, 2016, NA, NA), each = 10, length.out = 200),
#'   x1 = rnorm(200),
#'   outcome = rnorm(200)
#' )
#'
#' # Build stacked dataset
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#'
#' # Estimate propensity scores (simple example - pool across all cells)
#' # In practice, you may want to estimate separately by sub_exp x event_time
#' fit <- glm(treat ~ x1, family = binomial, data = stack)
#' stack[, phat := predict(fit, type = "response")]
#'
#' # Add propensity score weights
#' stack <- add_pscore_weights(stack, pscore_var = "phat")
#'
#' # Use the new weights in regression
#' # lm(outcome ~ treat * factor(event_time), data = stack, weights = q_weight_ps)
#'
#' @seealso \code{\link{build_stack}} for creating the initial stacked dataset,
#'   \code{\link{stackreg}} for fitting weighted regressions.
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper. Appendix A4.
#'
#' @export
add_pscore_weights <- function(stack_data,
                               pscore_var,
                               weight_var = NULL,
                               data_type = c("panel", "repeated_cross_section"),
                               output_col = "q_weight_ps") {

  # Match arguments
  data_type <- match.arg(data_type)

  # Validate inputs
  .validate_pscore_inputs(stack_data, pscore_var, weight_var, output_col)

  # Validate data_type
  .validate_data_type(data_type)

  # Work on a copy to avoid modifying in place unexpectedly
  # (though data.table semantics mean the returned object shares memory)
  dt <- data.table::copy(stack_data)

  # Compute inverse propensity weights
  .compute_ipw_weights(dt, pscore_var)

  # Compute Q-weights using propensity-weighted counts
  # Dispatch based on data_type (not weight_var presence)
  if (data_type == "repeated_cross_section") {
    .compute_q_weights_pscore_rcs(dt, pscore_var, weight_var, output_col)
  } else {
    .compute_q_weights_pscore_panel(dt, pscore_var, weight_var, output_col)
  }

  return(dt)
}


#' Validate inputs for add_pscore_weights
#' @noRd
.validate_pscore_inputs <- function(stack_data, pscore_var, weight_var,
                                    output_col) {

  # Check stack_data is a data.table or data.frame
  if (!inherits(stack_data, "data.frame")) {
    stop("'stack_data' must be a data.frame or data.table", call. = FALSE)
  }

  # Check required columns from build_stack exist
  required_cols <- c("sub_exp", "event_time", "treat")
  missing_cols <- required_cols[!required_cols %in% names(stack_data)]
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        paste0("Required column(s) not found: %s\n",
               "This function requires output from build_stack().\n",
               "Missing columns suggest the data was not created by build_stack()."),
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Check pscore_var exists
  if (!pscore_var %in% names(stack_data)) {
    stop(
      sprintf(
        "Propensity score variable '%s' not found in data.\nAvailable columns: %s",
        pscore_var, paste(names(stack_data), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Check pscore_var is numeric
  pscores <- stack_data[[pscore_var]]
  if (!is.numeric(pscores)) {
    stop(
      sprintf("Propensity score variable '%s' must be numeric, but got %s",
              pscore_var, class(pscores)[1]),
      call. = FALSE
    )
  }

  # Check for missing values
  if (anyNA(pscores)) {
    n_missing <- sum(is.na(pscores))
    stop(
      sprintf(
        "Propensity score variable '%s' contains %d missing value(s).\n%s",
        pscore_var, n_missing,
        "Please impute or remove observations with missing propensity scores."
      ),
      call. = FALSE
    )
  }

  # Check propensity scores are strictly in (0, 1)
  # Values at boundaries would cause division by zero or infinite weights
  if (any(pscores <= 0 | pscores >= 1)) {
    n_at_zero <- sum(pscores <= 0)
    n_at_one <- sum(pscores >= 1)
    stop(
      sprintf(
        paste0("Propensity scores must be strictly between 0 and 1.\n",
               "Found %d value(s) <= 0 and %d value(s) >= 1.\n",
               "Please trim extreme values before calling this function.\n",
               "Example: stack <- stack[%s > 0.01 & %s < 0.99]"),
        n_at_zero, n_at_one, pscore_var, pscore_var
      ),
      call. = FALSE
    )
  }

  # Check weight_var if provided
  if (!is.null(weight_var)) {
    if (!weight_var %in% names(stack_data)) {
      stop(
        sprintf(
          "Weight variable '%s' not found in data.\nAvailable columns: %s",
          weight_var, paste(names(stack_data), collapse = ", ")
        ),
        call. = FALSE
      )
    }

    w <- stack_data[[weight_var]]
    if (!is.numeric(w)) {
      stop(
        sprintf("Weight variable '%s' must be numeric, but got %s",
                weight_var, class(w)[1]),
        call. = FALSE
      )
    }

    if (any(w <= 0, na.rm = TRUE)) {
      stop(
        sprintf("Weight variable '%s' must contain only positive values", weight_var),
        call. = FALSE
      )
    }
  }

  # Check output_col is a valid name
  if (!is.character(output_col) || length(output_col) != 1) {
    stop("'output_col' must be a single character string", call. = FALSE)
  }

  # Check overlap: controls must exist in each sub_exp x event_time cell
  dt <- data.table::as.data.table(stack_data)
  cell_counts <- dt[, .(n_control = sum(treat == 0)), by = .(sub_exp, event_time)]
  zero_control_cells <- cell_counts[n_control == 0]
  if (nrow(zero_control_cells) > 0) {
    stop(
      sprintf(
        paste0("No control units found in %d sub_exp x event_time cell(s).\n",
               "Propensity score weighting requires controls in every cell.\n",
               "First few problematic cells: sub_exp = %s, event_time = %s"),
        nrow(zero_control_cells),
        paste(utils::head(zero_control_cells$sub_exp, 3), collapse = ", "),
        paste(utils::head(zero_control_cells$event_time, 3), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}


#' Compute inverse propensity weights (IPW) for ATT
#' @noRd
.compute_ipw_weights <- function(dt, pscore_var) {
  # For ATT:
  # - Treated: w_ATT = 1
  # - Control: w_ATT = p / (1 - p)

  dt[, ipw_weight := fifelse(
    treat == 1L,
    1.0,
    get(pscore_var) / (1 - get(pscore_var))
  )]

  invisible(dt)
}


#' Compute propensity-score-adjusted Q-weights for panel data (no event-time adjustment)
#' @noRd
.compute_q_weights_pscore_panel <- function(dt, pscore_var, weight_var = NULL,
                                            output_col) {

  # Determine whether to use survey weights
  use_survey_weights <- !is.null(weight_var)

  # Effective weight: IPW, times survey weight if provided
  if (use_survey_weights) {
    dt[, combined_weight := get(weight_var) * ipw_weight]
  }
  eff_w <- if (use_survey_weights) "combined_weight" else "ipw_weight"

  # IPW-weighted sample sizes at stack and sub_exp level
  .add_tc_counts(dt, wcols = eff_w,
                 out_treat = "stack_ipw_treat_n", out_control = "stack_ipw_control_n")
  .add_tc_counts(dt, wcols = eff_w, by = "sub_exp",
                 out_treat = "sub_ipw_treat_n", out_control = "sub_ipw_control_n")

  # Compute shares using IPW-weighted counts
  dt[, sub_ipw_treat_share := sub_ipw_treat_n / stack_ipw_treat_n]
  dt[, sub_ipw_control_share := sub_ipw_control_n / stack_ipw_control_n]

  # Compute propensity-adjusted Q-weight
  # For treated: Q^ps = 1 (or survey_weight if provided)
  # For control: Q^ps = (sub_ipw_treat_share / sub_ipw_control_share) * IPW
  if (use_survey_weights) {
    dt[, (output_col) := combined_weight]
    dt[treat == 0L, (output_col) := combined_weight * sub_ipw_treat_share / sub_ipw_control_share]
  } else {
    dt[, (output_col) := ipw_weight]
    dt[treat == 0L, (output_col) := ipw_weight * sub_ipw_treat_share / sub_ipw_control_share]
  }

  # Clean up intermediate columns
  cols_to_remove <- c("ipw_weight",
                      "stack_ipw_treat_n", "stack_ipw_control_n",
                      "sub_ipw_treat_n", "sub_ipw_control_n",
                      "sub_ipw_treat_share", "sub_ipw_control_share")
  if (use_survey_weights) {
    cols_to_remove <- c(cols_to_remove, "combined_weight")
  }
  dt[, (cols_to_remove) := NULL]

  invisible(dt)
}


#' Compute propensity-score-adjusted Q-weights for RCS data (with event-time adjustment)
#' @noRd
.compute_q_weights_pscore_rcs <- function(dt, pscore_var, weight_var = NULL,
                                          output_col) {

  # Determine whether to use survey weights
  use_survey_weights <- !is.null(weight_var)

  # Effective weight: IPW, times survey weight if provided
  if (use_survey_weights) {
    dt[, combined_weight := get(weight_var) * ipw_weight]
  }
  eff_w <- if (use_survey_weights) "combined_weight" else "ipw_weight"

  # IPW-weighted counts at stack, sub-experiment, event-time, and
  # sub-exp x event-time levels (event-time levels give the repeated
  # cross-section composition adjustment)
  .add_tc_counts(dt, wcols = eff_w,
                 out_treat = "stack_cw_treat_n", out_control = "stack_cw_control_n")
  .add_tc_counts(dt, wcols = eff_w, by = "sub_exp",
                 out_treat = "sub_cw_treat_n", out_control = "sub_cw_control_n")
  .add_tc_counts(dt, wcols = eff_w, by = "event_time",
                 out_treat = "stack_cw_treat_ne", out_control = "stack_cw_control_ne")
  .add_tc_counts(dt, wcols = eff_w, by = c("sub_exp", "event_time"),
                 out_treat = "sub_cw_treat_ne", out_control = "sub_cw_control_ne")

  # Compute shares
  dt[, sub_cw_numerator_share := sub_cw_treat_n / stack_cw_treat_n]
  dt[, sub_cw_etime_treat_share := sub_cw_treat_ne / stack_cw_treat_ne]
  dt[, sub_cw_etime_control_share := sub_cw_control_ne / stack_cw_control_ne]

  # Compute Q-weights for repeated cross-section (both treated and control get adjustment)
  dt[treat == 1L, (output_col) := sub_cw_numerator_share / sub_cw_etime_treat_share]
  dt[treat == 0L, (output_col) := sub_cw_numerator_share / sub_cw_etime_control_share]

  # Final weight = combined_weight x Q^ps (or ipw_weight if no survey weights)
  if (use_survey_weights) {
    dt[, (output_col) := combined_weight * get(output_col)]
  } else {
    dt[, (output_col) := ipw_weight * get(output_col)]
  }

  # Clean up intermediate columns
  cols_to_remove <- c("ipw_weight",
                      "stack_cw_treat_n", "stack_cw_control_n",
                      "sub_cw_treat_n", "sub_cw_control_n",
                      "stack_cw_treat_ne", "stack_cw_control_ne",
                      "sub_cw_treat_ne", "sub_cw_control_ne",
                      "sub_cw_numerator_share",
                      "sub_cw_etime_treat_share", "sub_cw_etime_control_share")
  if (use_survey_weights) {
    cols_to_remove <- c(cols_to_remove, "combined_weight")
  }
  dt[, (cols_to_remove) := NULL]

  invisible(dt)
}
