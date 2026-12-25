#' Fit a Stacked Difference-in-Differences Regression
#'
#' Fits a weighted event study regression using the stacked dataset and
#' Q-weights from \code{\link{build_stack}}. By default, uses the \pkg{fixest}
#' package for fast estimation with clustered standard errors.
#'
#' @param stack_data A data.table created by \code{\link{build_stack}}.
#' @param outcome_var Character. Name of the outcome variable.
#' @param cluster_var Character or NULL. Name of the variable for clustering
#'   standard errors. Default is NULL (no clustering).
#' @param ref_period Integer. Reference event time period (normalized to zero).
#'   Default is -1 (the period immediately before treatment).
#' @param covariates Character vector or NULL. Names of additional control
#'   variables to include. Default is NULL.
#' @param model Character. \code{"event_study"} (default) estimates a full
#'   set of treat-by-event-time coefficients; \code{"att"} estimates a
#'   single average treatment effect (the coefficient on treat x post).
#' @param fe Character. \code{"saturated"} (default) uses no fixed effects:
#'   the design is saturated in treatment status and event time (plus a
#'   treat main effect and intercept). \code{"interacted"} absorbs
#'   unit-by-sub-experiment and time-by-sub-experiment fixed effects (the
#'   canonical stacked DiD specification, e.g.
#'   \code{y ~ treat:post | unit^sub_exp + time^sub_exp}); requires
#'   \pkg{fixest} and the \code{unit_var}/\code{time_var} arguments.
#' @param unit_var,time_var Character or NULL. Names of the unit and
#'   calendar-time columns in the stack; required when
#'   \code{fe = "interacted"}.
#' @param by_group Logical. If TRUE, the requested model is additionally
#'   estimated separately within each timing group (sub-experiment) and a
#'   \code{stackreg_groups} object is returned carrying the per-cohort
#'   fits, the pooled fit, and each cohort's aggregation weight (its share
#'   of total treated Q-weight, so pooled ATT = sum of weight x cohort
#'   ATT). Pass the object to \code{\link{stack_plot}} (overlaid or
#'   faceted event studies; a cohort coefficient plot for
#'   \code{model = "att"}) or \code{\link{stack_coefs}} (tidy per-cohort
#'   coefficients). Works with duck stacks at full speed. Note that
#'   cohorts sharing control units are not independent experiments, so
#'   comparing per-cohort confidence intervals across cohorts is
#'   informal.
#'
#' @return A regression model object. If \pkg{fixest} is available, returns
#'   a \code{fixest} object. Otherwise, returns an \code{lm} object.
#'   The returned model has an \code{avg_post_att} attribute containing the
#'   average post-period ATT (average of coefficients for event_time >= 0;
#'   for \code{model = "att"} it is simply the single estimated effect)
#'   computed using the delta method. Access it with
#'   \code{attr(model, "avg_post_att")}, which returns a list with elements:
#'   \code{estimate} (the average effect), \code{se} (standard error),
#'   \code{ci_lower} and \code{ci_upper} (95 percent confidence interval bounds),
#'   and \code{n_periods} (number of post-treatment periods averaged;
#'   \code{NA} for \code{model = "att"}).
#'
#' @details
#' The regression specification is:
#' \deqn{Y_{sae} = \alpha + \sum_{h \neq ref} \delta_h \cdot D_{sa} \cdot 1[e=h]
#'   + \sum_{h \neq ref} \lambda_h \cdot 1[e=h] + \beta D_{sa} + \varepsilon_{sae}}
#'
#' where \eqn{D_{sa}} is the treatment indicator, \eqn{e} is event time, and
#' \eqn{ref} is the reference period. The coefficients \eqn{\delta_h} are
#' the event study coefficients representing the treatment effect at each
#' event time relative to the reference period.
#'
#' The regression is weighted by the Q-weights computed in
#' \code{\link{build_stack}}.
#'
#' @examples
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
#' # Build stack
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#'
#' # Fit regression
#' model <- stackreg(stack, "outcome", cluster_var = "state")
#'
#' # View results
#' summary(model)
#'
#' @seealso \code{\link{build_stack}} for creating the stacked dataset,
#'   \code{\link{stack_plot}} for visualizing results.
#'
#' @export
stackreg <- function(stack_data,
                     outcome_var,
                     cluster_var = NULL,
                     ref_period = -1L,
                     covariates = NULL,
                     model = c("event_study", "att"),
                     fe = c("saturated", "interacted"),
                     unit_var = NULL,
                     time_var = NULL,
                     by_group = FALSE) {

  model <- match.arg(model)
  fe <- match.arg(fe)

  if (fe == "interacted") {
    if (!requireNamespace("fixest", quietly = TRUE)) {
      stop("fe = 'interacted' requires the 'fixest' package", call. = FALSE)
    }
    if (!inherits(stack_data, "stack_duck") &&
        (is.null(unit_var) || is.null(time_var))) {
      stop("fe = 'interacted' requires unit_var and time_var (the unit and ",
           "calendar-time columns of the stack)", call. = FALSE)
    }
  }

  # DuckDB-backed stacks: exact compressed-cell WLS inside DuckDB
  if (inherits(stack_data, "stack_duck")) {
    fitted <- .stackreg_duck(stack_data, outcome_var, cluster_var,
                             ref_period, covariates, model = model,
                             by_group = by_group, fe = fe)
    if (by_group) return(fitted)
    if (model == "att") {
      attr(fitted, "avg_post_att") <- .compute_static_att(fitted)
    } else {
      attr(fitted, "avg_post_att") <- .compute_avg_post_att(fitted, ref_period)
    }
    return(fitted)
  }

  # Per-timing-group estimation: fit within each sub-experiment, plus the
  # pooled model and the cohort aggregation weights
  if (by_group) {
    if (!"sub_exp" %in% names(stack_data)) {
      stop("'stack_data' does not contain 'sub_exp' column. ",
           "Did you create it with build_stack()?", call. = FALSE)
    }
    return(.stackreg_by_group(data.table::as.data.table(stack_data),
                              outcome_var, cluster_var, ref_period,
                              covariates, model, fe, unit_var, time_var))
  }

  # Validate inputs
  if (!inherits(stack_data, "data.frame")) {
    stop("'stack_data' must be a data.frame or data.table", call. = FALSE)
  }

  if (!outcome_var %in% names(stack_data)) {
    stop(sprintf("Outcome variable '%s' not found in data", outcome_var),
         call. = FALSE)
  }

  if (!"q_weight" %in% names(stack_data)) {
    stop("'stack_data' does not contain 'q_weight' column. ",
         "Did you create it with build_stack()?", call. = FALSE)
  }

  if (!"event_time" %in% names(stack_data)) {
    stop("'stack_data' does not contain 'event_time' column. ",
         "Did you create it with build_stack()?", call. = FALSE)
  }

  if (!"treat" %in% names(stack_data)) {
    stop("'stack_data' does not contain 'treat' column. ",
         "Did you create it with build_stack()?", call. = FALSE)
  }

  if (!is.null(cluster_var) && !cluster_var %in% names(stack_data)) {
    stop(sprintf("Cluster variable '%s' not found in data", cluster_var),
         call. = FALSE)
  }

  if (!is.null(covariates)) {
    missing_covs <- covariates[!covariates %in% names(stack_data)]
    if (length(missing_covs) > 0) {
      stop(sprintf("Covariate(s) not found in data: %s",
                   paste(missing_covs, collapse = ", ")),
           call. = FALSE)
    }
  }

  # Check if ref_period exists in data (event-study models only)
  if (model == "event_study") {
    event_times <- unique(stack_data$event_time)
    if (!ref_period %in% event_times) {
      stop(sprintf(
        "Reference period %d not found in data. Available event times: %s",
        ref_period, paste(sort(event_times), collapse = ", ")
      ), call. = FALSE)
    }
  }

  if (fe == "interacted") {
    missing_fe_vars <- setdiff(c(unit_var, time_var), names(stack_data))
    if (length(missing_fe_vars) > 0) {
      stop(sprintf("Variable(s) not found in data: %s",
                   paste(missing_fe_vars, collapse = ", ")), call. = FALSE)
    }
  }
  if (model == "att" && !"post" %in% names(stack_data)) {
    stop("'stack_data' does not contain 'post' column. ",
         "Did you create it with build_stack()?", call. = FALSE)
  }

  # Check if fixest is available
  has_fixest <- requireNamespace("fixest", quietly = TRUE)

  if (has_fixest) {
    fitted <- .stackreg_fixest(stack_data, outcome_var, cluster_var,
                               ref_period, covariates,
                               model = model, fe = fe,
                               unit_var = unit_var, time_var = time_var)
  } else {
    message("Package 'fixest' not available. Using base R lm().",
            "\nInstall fixest for faster estimation: install.packages('fixest')")
    if (model == "att") {
      fitted <- .stackreg_att_lm(stack_data, outcome_var, covariates)
    } else {
      fitted <- .stackreg_lm(stack_data, outcome_var, ref_period, covariates)
    }
  }

  # Compute the treatment-effect summary and attach as attribute
  if (model == "att") {
    attr(fitted, "avg_post_att") <- .compute_static_att(fitted)
  } else {
    attr(fitted, "avg_post_att") <- .compute_avg_post_att(fitted, ref_period)
  }

  return(fitted)
}


#' Fit stacked regression with fixest
#' @noRd
.stackreg_fixest <- function(stack_data, outcome_var, cluster_var,
                              ref_period, covariates,
                              model = "event_study", fe = "saturated",
                              unit_var = NULL, time_var = NULL) {

  # Right-hand side by model:
  #   event_study, saturated:  treat * i(event_time, ref)
  #   event_study, interacted: i(event_time, treat, ref)   (levels absorbed)
  #   att, saturated:          treat * post
  #   att, interacted:         treat:post                  (levels absorbed)
  if (model == "att") {
    rhs <- if (fe == "interacted") "treat:post" else "treat * post"
  } else {
    rhs <- if (fe == "interacted") {
      sprintf("i(event_time, treat, ref = %d)", ref_period)
    } else {
      sprintf("treat * i(event_time, ref = %d)", ref_period)
    }
  }
  if (!is.null(covariates)) {
    rhs <- paste(rhs, "+", paste(covariates, collapse = " + "))
  }

  fml_str <- sprintf("%s ~ %s", outcome_var, rhs)
  if (fe == "interacted") {
    fml_str <- sprintf("%s | %s^sub_exp + %s^sub_exp",
                       fml_str, unit_var, time_var)
  }

  fml <- stats::as.formula(fml_str)

  # Build cluster formula if provided
  if (!is.null(cluster_var)) {
    cluster_fml <- stats::as.formula(paste0("~", cluster_var))
  } else {
    cluster_fml <- NULL
  }

  # Fit model
  model <- fixest::feols(
    fml,
    data = stack_data,
    weights = stack_data$q_weight,
    cluster = cluster_fml
  )

  return(model)
}


#' Fit stacked regression with base R lm
#' @noRd
.stackreg_lm <- function(stack_data, outcome_var, ref_period, covariates) {

  # Copy only the columns the regression needs (avoids duplicating the full
  # stack just to add a factor column)
  keep_cols <- unique(c(outcome_var, "treat", "event_time", "q_weight", covariates))
  dt <- data.table::as.data.table(stack_data)[, keep_cols, with = FALSE]

  # Convert event_time to factor with ref_period as reference
  event_times <- sort(unique(dt$event_time))
  # Reorder so reference is first (becomes the base level)
  event_order <- c(ref_period, event_times[event_times != ref_period])
  dt[, event_time_f := factor(event_time, levels = event_order)]

  # Build formula
  if (is.null(covariates)) {
    fml_str <- sprintf("%s ~ treat * event_time_f", outcome_var)
  } else {
    cov_str <- paste(covariates, collapse = " + ")
    fml_str <- sprintf("%s ~ treat * event_time_f + %s", outcome_var, cov_str)
  }

  fml <- stats::as.formula(fml_str)

  # Fit model
  model <- stats::lm(fml, data = dt, weights = dt$q_weight)

  return(model)
}


#' Fit the static (single-ATT) model with base R lm
#' @noRd
.stackreg_att_lm <- function(stack_data, outcome_var, covariates) {
  keep_cols <- unique(c(outcome_var, "treat", "post", "q_weight", covariates))
  dt <- data.table::as.data.table(stack_data)[, keep_cols, with = FALSE]

  if (is.null(covariates)) {
    fml_str <- sprintf("%s ~ treat * post", outcome_var)
  } else {
    fml_str <- sprintf("%s ~ treat * post + %s", outcome_var,
                       paste(covariates, collapse = " + "))
  }
  stats::lm(stats::as.formula(fml_str), data = dt, weights = dt$q_weight)
}

#' The static ATT: the treat x post (or treat:post) coefficient
#' @noRd
.compute_static_att <- function(model, conf_level = 0.95) {
  coefs <- stats::coef(model)
  idx <- which(names(coefs) %in% c("treat:post", "post:treat"))
  if (length(idx) != 1) {
    stop("Could not find the treat x post coefficient in the model",
         call. = FALSE)
  }
  est <- unname(coefs[idx])
  se <- unname(sqrt(diag(stats::vcov(model))[idx]))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  list(
    estimate = est,
    se = se,
    ci_lower = est - z * se,
    ci_upper = est + z * se,
    n_periods = NA_integer_,
    conf_level = conf_level
  )
}

#' Compute average post-period ATT using the delta method
#'
#' @param model A fitted model from stackreg
#' @param ref_period The reference period used in the model
#' @param conf_level Confidence level for the interval (default 0.95)
#' @return A list with estimate, se, ci_lower, ci_upper, and n_periods
#' @noRd
.compute_avg_post_att <- function(model, ref_period, conf_level = 0.95) {

  # Get coefficients and vcov

  coefs <- stats::coef(model)
  vcov_mat <- stats::vcov(model)
  coef_names <- names(coefs)

  # Find post-period interaction coefficients (event_time >= 0)
  if (inherits(model, "fixest")) {
    # Pattern: treat:event_time::X where X >= 0 (treat * i(event_time, ref))
    pattern <- "^treat:event_time::([0-9]+)$"
    is_post <- grepl(pattern, coef_names)
    if (!any(is_post)) {
      # i(event_time, treat, ref) naming (fe = "interacted")
      pattern <- "^event_time::([0-9]+):treat$"
      is_post <- grepl(pattern, coef_names)
    }
  } else {
    # Pattern: treat:event_time_fX where X >= 0
    pattern <- "^treat:event_time_f([0-9]+)$"
    is_post <- grepl(pattern, coef_names)
  }

  if (!any(is_post)) {
    return(list(
      estimate = NA_real_,
      se = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      n_periods = 0L
    ))
  }

  # Extract post-period coefficients
  post_coefs <- coefs[is_post]
  post_vcov <- vcov_mat[is_post, is_post, drop = FALSE]
  n_periods <- length(post_coefs)

  # Compute average (simple mean)
  avg_estimate <- mean(post_coefs)

  # Compute SE using delta method
  # For average: Var(avg) = w' V w where w = (1/k, 1/k, ..., 1/k)
  # This equals (1/k^2) * sum(V)
  weights <- rep(1 / n_periods, n_periods)
  avg_var <- as.numeric(t(weights) %*% post_vcov %*% weights)
  avg_se <- sqrt(avg_var)

  # Compute confidence interval
  alpha <- 1 - conf_level
  z <- stats::qnorm(1 - alpha / 2)
  ci_lower <- avg_estimate - z * avg_se
  ci_upper <- avg_estimate + z * avg_se

  return(list(
    estimate = avg_estimate,
    se = avg_se,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    n_periods = as.integer(n_periods),
    conf_level = conf_level
  ))
}
