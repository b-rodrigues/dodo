## Timing-group (sub-experiment) summary table for a stacked DiD design.
##
## stack_summary() assembles, in one place, the pieces the package otherwise
## splits between kappa_trade_offs(screen = TRUE) (masses, precision vs
## corrective weights, the design divergence D) and stackreg(by_group = TRUE)
## (per-cohort ATT, SE). It prints a per-timing-group table followed by the D
## formula and the two aggregation identities:
##   * precision-weighted ATTs  == the unweighted stacked TWFE coefficient
##   * corrective-weighted ATTs == the Q-weighted stacked TWFE coefficient
## When the stack was built with population/survey weights, the weight columns
## and the divergence D are recast on that mass basis automatically.

#' Timing-group summary of a stacked DiD design
#'
#' Builds a one-row-per-timing-group (sub-experiment) summary table for a
#' stacked difference-in-differences design and reports the two aggregation
#' identities that connect the sub-experiment ATTs to the stacked two-way
#' fixed-effects (TWFE) estimates.
#'
#' The table has one row per sub-experiment (adoption cohort) plus a pooled
#' \code{Total} row, with columns: number of observations, observation share,
#' number of treated units, treated-observation share, the \emph{precision}
#' weight (\eqn{w_a^S}, what an unweighted stacked TWFE implicitly places on
#' each cohort), the \emph{corrective} Q-weight (\eqn{w_a^T}, the treated-mass
#' share the design targets), their difference, and the cohort ATT, its
#' standard error, and its p-value.
#'
#' Underneath the table it prints:
#' \enumerate{
#'   \item the design-divergence statistic
#'     \eqn{D = \sum_a |w_a^S - w_a^T|} written out, with the largest
#'     single-cohort gap (the \dQuote{D-gap});
#'   \item the precision-weighted aggregate
#'     \eqn{\sum_a w_a^S \cdot ATT_a} shown to match the \emph{unweighted}
#'     stacked TWFE coefficient;
#'   \item the corrective-weighted aggregate
#'     \eqn{\sum_a w_a^T \cdot ATT_a} shown to match the \emph{Q-weighted}
#'     stacked TWFE coefficient (the target ATT).
#' }
#'
#' Precision and corrective weights are computed from the effective
#' sub-experiment masses \eqn{m_a^D} (treated) and \eqn{m_a^C} (control):
#' \deqn{S_a = \frac{m_a^D m_a^C}{m_a^D + m_a^C}, \quad
#'       w_a^S = \frac{S_a}{\sum_b S_b}, \quad
#'       w_a^T = \frac{m_a^D}{\sum_b m_b^D}.}
#' Under the default \code{weight_type = "unit_weights"} the masses are counts
#' of treated and control units, so \eqn{w_a^T} is the treated-unit share.
#' When the stack was built with population or survey weights the masses (and
#' therefore \eqn{w_a^S}, \eqn{w_a^T}, and \eqn{D}) are recast on that basis;
#' the header reports which basis is in force.
#'
#' @param stack_data A data.table created by \code{\link{build_stack}}. The
#'   design settings are read from the \code{stacked_meta} attribute that
#'   \code{build_stack} stamps on the stack; supply the \code{weight_type} /
#'   \code{pop_var} / \code{weight_var} / \code{unit_var} / \code{time_var}
#'   arguments only to override them (e.g. for a hand-built stack).
#' @param outcome_var Character. Name of the outcome variable.
#' @param cluster_var Character or NULL. Variable for clustering standard
#'   errors. Default NULL.
#' @param ref_period Integer. Reference event time (normalized to zero).
#'   Default -1.
#' @param covariates Character vector or NULL. Additional controls. Default
#'   NULL.
#' @param model Character. \code{"event_study"} (default) reports the average
#'   post-period ATT per cohort; \code{"att"} reports the single treat x post
#'   effect.
#' @param fe Character. \code{"saturated"} (default) or \code{"interacted"}
#'   (the canonical \code{unit^sub_exp + time^sub_exp} stacked TWFE; requires
#'   \pkg{fixest} and \code{unit_var}/\code{time_var}).
#' @param unit_var,time_var Character or NULL. Unit and calendar-time columns.
#'   Read from \code{stacked_meta} when NULL; \code{unit_var} is required to
#'   count treated units and form masses.
#' @param weight_type,pop_var,weight_var Optional overrides for the weighting
#'   basis used to form the masses. When NULL they are taken from
#'   \code{stacked_meta}.
#' @param conf_level Numeric. Confidence level for the reported intervals used
#'   in the delta-method SEs. Default 0.95.
#' @param digits Integer. Digits used when printing. Default 4.
#'
#' @return An object of class \code{stack_summary} (a list) with elements
#'   \code{table} (a data.table, the per-cohort rows plus a \code{Total} row),
#'   \code{D}, \code{d_gap} (list with \code{cohort} and \code{gap}),
#'   \code{precision} and \code{corrective} (each a list with the weighted-sum
#'   aggregate and the matching TWFE coefficient), \code{weight_basis} (a
#'   human-readable label), and the call settings. A \code{print} method
#'   renders the table and the formulas.
#'
#' @examples
#' \donttest{
#' data(medicaid)
#' stack <- build_stack(medicaid, "year", "state", "adopt_year",
#'                      kappa_pre = 3, kappa_post = 2)
#' stack_summary(stack, "uninsured", cluster_var = "state")
#' }
#'
#' @seealso \code{\link{stackreg}} for the underlying estimation,
#'   \code{\link{kappa_trade_offs}} for the outcome-free design screen.
#' @export
stack_summary <- function(stack_data,
                          outcome_var,
                          cluster_var = NULL,
                          ref_period = -1L,
                          covariates = NULL,
                          model = c("event_study", "att"),
                          fe = c("interacted", "saturated"),
                          unit_var = NULL,
                          time_var = NULL,
                          weight_type = NULL,
                          pop_var = NULL,
                          weight_var = NULL,
                          conf_level = 0.95,
                          digits = 4) {

  model <- match.arg(model)
  fe <- match.arg(fe)

  if (inherits(stack_data, "stack_duck")) {
    stop("stack_summary() needs an in-memory stack; collect the duck stack ",
         "first with duck_collect().", call. = FALSE)
  }
  if (!inherits(stack_data, "data.frame")) {
    stop("'stack_data' must be a data.frame or data.table from build_stack()",
         call. = FALSE)
  }
  dt <- data.table::as.data.table(stack_data)
  for (col in c("sub_exp", "treat", "q_weight")) {
    if (!col %in% names(dt)) {
      stop("'stack_data' is missing the '", col, "' column. ",
           "Did you create it with build_stack()?", call. = FALSE)
    }
  }
  if (!outcome_var %in% names(dt)) {
    stop(sprintf("Outcome variable '%s' not found in data", outcome_var),
         call. = FALSE)
  }

  # Recover the design settings stamped by build_stack, letting explicit
  # arguments win.
  meta <- attr(stack_data, "stacked_meta")
  if (is.null(meta)) meta <- list()
  pick <- function(x, key, default = NULL) {
    if (!is.null(x)) return(x)
    if (!is.null(meta[[key]])) return(meta[[key]])
    default
  }
  weight_type <- pick(weight_type, "weight_type", "unit_weights")
  pop_var     <- pick(pop_var, "pop_var")
  weight_var  <- pick(weight_var, "weight_var")
  unit_var    <- pick(unit_var, "unit_var")
  time_var    <- pick(time_var, "time_var")

  if (is.null(unit_var) || !unit_var %in% names(dt)) {
    stop("stack_summary() needs 'unit_var' to count treated units and form ",
         "sub-experiment masses. Pass unit_var, or rebuild the stack with ",
         "build_stack() so it is stamped on the data.", call. = FALSE)
  }

  # The precision-weighting identity (Proposition 1) holds for the canonical
  # interacted stacked TWFE (unit^sub_exp + time^sub_exp). Fall back to the
  # saturated spec only when that is not feasible, and flag it.
  interacted_ok <- requireNamespace("fixest", quietly = TRUE) &&
    !is.null(time_var) && time_var %in% names(dt)
  if (fe == "interacted" && !interacted_ok) {
    warning("Falling back to fe = 'saturated' (interacted needs fixest and ",
            "unit_var/time_var). The precision identity is exact only for the ",
            "canonical interacted stacked TWFE.", call. = FALSE)
    fe <- "saturated"
  }

  ## ---- 1. per-cohort masses, counts, precision and corrective weights ------
  cm <- .summary_cohort_masses(dt, unit_var, weight_type, pop_var, weight_var)

  ## ---- 2. per-cohort ATTs, SEs (Q-weighted) and the two pooled TWFE fits ----
  groups <- stackreg(dt, outcome_var, cluster_var = cluster_var,
                     ref_period = ref_period, covariates = covariates,
                     model = model, fe = fe,
                     unit_var = unit_var, time_var = time_var,
                     by_group = TRUE)

  att_of <- function(g) attr(groups$models[[as.character(g)]], "avg_post_att")
  cm[, att := vapply(sub_exp, function(g) att_of(g)$estimate, numeric(1))]
  cm[, se  := vapply(sub_exp, function(g) att_of(g)$se, numeric(1))]
  cm[, p_value := 2 * stats::pnorm(-abs(att / se))]

  # Precision-weighted aggregate = the stacked TWFE weighted by the raw design
  # mass (i.e. the Q-weights with the control-side correction removed). Under
  # weight_type = "unit_weights" the raw mass is 1, so this is the ordinary
  # unweighted TWFE; under population/survey weighting it is the uncorrected
  # mass-weighted TWFE, whose implicit cohort weights are the S_a below.
  dt_base <- .summary_base_weights(dt, unit_var, weight_type, pop_var,
                                   weight_var)
  dt_base[, q_weight := w_base]
  precision_fit <- stackreg(dt_base, outcome_var, cluster_var = cluster_var,
                            ref_period = ref_period, covariates = covariates,
                            model = model, fe = fe,
                            unit_var = unit_var, time_var = time_var)
  twfe_precision <- attr(precision_fit, "avg_post_att")$estimate
  twfe_corrective <- attr(groups$pooled, "avg_post_att")$estimate
  pooled_att <- attr(groups$pooled, "avg_post_att")

  ## ---- 3. shares, divergence D and the D-gap -------------------------------
  data.table::setorder(cm, sub_exp)
  cm[, valid := m_treated > 0 & m_control > 0]
  cm[, obs_share := n_obs / sum(n_obs)]
  cm[, treated_obs_share := n_treated_obs / sum(n_treated_obs)]
  cm[, `:=`(w_precision = NA_real_, w_corrective = NA_real_)]
  cm[valid == TRUE, `:=`(
    w_corrective = m_treated / sum(m_treated),
    w_precision = {
      s <- m_treated * m_control / (m_treated + m_control)
      s / sum(s)
    }
  )]
  cm[, w_diff := w_precision - w_corrective]

  D <- sum(abs(cm$w_diff), na.rm = TRUE)
  gaps <- abs(cm$w_diff)
  gap_i <- if (any(!is.na(gaps))) which.max(gaps) else NA_integer_
  d_gap <- list(
    cohort = if (is.na(gap_i)) NA else cm$sub_exp[gap_i],
    gap = if (is.na(gap_i)) NA_real_ else gaps[gap_i]
  )

  agg_precision <- sum(cm$w_precision * cm$att, na.rm = TRUE)
  agg_corrective <- sum(cm$w_corrective * cm$att, na.rm = TRUE)

  ## ---- 4. assemble the display table with a pooled Total row ---------------
  tab <- cm[, .(sub_exp, n_obs, obs_share, n_treated_units,
                treated_obs_share, w_precision, w_corrective, w_diff,
                att, se, p_value)]
  total <- data.table::data.table(
    sub_exp = NA_real_,
    n_obs = sum(cm$n_obs),
    obs_share = sum(cm$obs_share),
    n_treated_units = sum(cm$n_treated_units),
    treated_obs_share = sum(cm$treated_obs_share),
    w_precision = sum(cm$w_precision, na.rm = TRUE),
    w_corrective = sum(cm$w_corrective, na.rm = TRUE),
    w_diff = sum(cm$w_diff, na.rm = TRUE),
    att = pooled_att$estimate,
    se = pooled_att$se,
    p_value = 2 * stats::pnorm(-abs(pooled_att$estimate / pooled_att$se))
  )
  tab_full <- data.table::rbindlist(list(tab, total), use.names = TRUE)

  structure(
    list(
      table = tab_full[],
      cohorts = cm[],
      D = D,
      d_gap = d_gap,
      precision = list(weighted_sum = agg_precision, twfe = twfe_precision),
      corrective = list(weighted_sum = agg_corrective, twfe = twfe_corrective),
      pooled = pooled_att,
      weight_type = weight_type,
      weight_basis = .weight_basis_label(weight_type, pop_var, weight_var),
      model = model, fe = fe,
      outcome_var = outcome_var,
      conf_level = conf_level,
      digits = digits
    ),
    class = "stack_summary"
  )
}

#' Effective sub-experiment masses and observation counts per timing group.
#'
#' Mirrors the mass definitions used by the kappa design screen, but computed
#' from the built stack (which is already the windowed subset) so the summary
#' reflects exactly the data that will be estimated.
#' @noRd
.summary_cohort_masses <- function(dt, unit_var, weight_type, pop_var,
                                    weight_var) {
  mass_expr <- switch(
    weight_type,
    unit_weights = if (is.null(weight_var)) quote(1) else
      substitute(sum(as.numeric(get(wv))), list(wv = weight_var)),
    population_between = ,
    pop_constant = substitute(max(as.numeric(get(pv))), list(pv = pop_var)),
    pop_total_periods = ,
    pop_period_specific = substitute(sum(as.numeric(get(pv))),
                                     list(pv = pop_var)),
    sample_share = quote(as.numeric(.N)),
    quote(1)
  )
  per_unit <- dt[, .(
    mass = eval(mass_expr),
    treat = as.integer(any(treat == 1L))
  ), by = c("sub_exp", unit_var)]

  masses <- per_unit[, .(
    m_treated = sum(mass[treat == 1L]),
    m_control = sum(mass[treat == 0L]),
    n_treated_units = sum(treat == 1L),
    n_control_units = sum(treat == 0L)
  ), by = sub_exp]

  counts <- dt[, .(
    n_obs = .N,
    n_treated_obs = sum(treat == 1L)
  ), by = sub_exp]

  merge(masses, counts, by = "sub_exp")
}

#' Raw design mass per observation (the Q-weight before the control-side
#' correction): each unit-period carries its unit's effective mass. Used to
#' build the precision-weighting benchmark regression. Reduces to 1 (uniform)
#' under weight_type = "unit_weights".
#' @noRd
.summary_base_weights <- function(dt, unit_var, weight_type, pop_var,
                                  weight_var) {
  mass_expr <- switch(
    weight_type,
    unit_weights = if (is.null(weight_var)) quote(1) else
      substitute(sum(as.numeric(get(wv))), list(wv = weight_var)),
    population_between = ,
    pop_constant = substitute(max(as.numeric(get(pv))), list(pv = pop_var)),
    pop_total_periods = ,
    pop_period_specific = substitute(sum(as.numeric(get(pv))),
                                     list(pv = pop_var)),
    sample_share = quote(as.numeric(.N)),
    quote(1)
  )
  out <- data.table::copy(dt)
  out[, w_base := eval(mass_expr), by = c("sub_exp", unit_var)]
  out
}

#' @noRd
.weight_basis_label <- function(weight_type, pop_var, weight_var) {
  switch(
    weight_type,
    unit_weights = if (is.null(weight_var))
      "unit counts" else
      sprintf("survey-weighted counts (weight_var = '%s')", weight_var),
    population_between = sprintf("population, between only (pop_var = '%s')", pop_var),
    pop_constant = sprintf("population, constant (pop_var = '%s')", pop_var),
    pop_total_periods = sprintf("population, total person-periods (pop_var = '%s')", pop_var),
    pop_period_specific = sprintf("population, period-specific (pop_var = '%s')", pop_var),
    sample_share = "sample share (observation counts)",
    weight_type
  )
}

#' @export
print.stack_summary <- function(x, ...) {
  digits <- x$digits
  is_pop <- !identical(x$weight_type, "unit_weights") &&
    !identical(x$weight_type, "sample_share")
  # Notation adapts to the mass basis (units vs population/people).
  dsym <- if (is_pop) "M" else "N"

  cat(sprintf("Stacked DiD summary by timing group (%s, fe = %s)\n",
              ifelse(x$model == "att", "static ATT", "event study"),
              x$fe))
  cat(sprintf("Outcome: %s   |   weight basis: %s\n\n",
              x$outcome_var, x$weight_basis))

  # ---- the table ----
  tab <- data.table::as.data.table(as.data.frame(x$table))
  fnum <- function(v, d) formatC(v, format = "f", digits = d)
  disp <- data.table::data.table(
    group  = ifelse(is.na(tab$sub_exp), "Total",
                    formatC(tab$sub_exp, format = "g")),
    n_obs  = formatC(tab$n_obs, format = "d", big.mark = ","),
    obs_sh = fnum(tab$obs_share, digits),
    n_trt  = formatC(tab$n_treated_units, format = "d", big.mark = ","),
    trt_sh = fnum(tab$treated_obs_share, digits),
    w_prec = fnum(tab$w_precision, digits),
    w_corr = fnum(tab$w_corrective, digits),
    w_diff = fnum(tab$w_diff, digits),
    ATT    = fnum(tab$att, digits),
    SE     = fnum(tab$se, digits),
    p      = fnum(tab$p_value, digits)
  )
  data.table::setnames(
    disp,
    c("group", "n_obs", "obs_sh", "n_trt", "trt_sh", "w_prec", "w_corr",
      "w_diff", "ATT", "SE", "p"),
    c("group", "N obs", "obs shr", "N trt", "trt shr", "precis wt",
      "correc wt", "wS - wT", "ATT", "SE", "p-val")
  )
  print(disp, row.names = FALSE, class = FALSE)

  # ---- design divergence D and the D-gap ----
  cat(sprintf("\nDesign divergence (from adoption dates alone; %s = %s mass):\n",
              dsym, x$weight_basis))
  cat(sprintf("  S_a = (%s_a^D * %s_a^C) / (%s_a^D + %s_a^C)"                      , dsym, dsym, dsym, dsym))
  cat("      [precision mass of sub-experiment a]\n")
  cat(sprintf("  precision  weight  w_a^S = S_a / sum_b S_b\n"))
  cat(sprintf("  corrective weight  w_a^T = %s_a^D / sum_b %s_b^D\n", dsym, dsym))
  cat(sprintf("  D = sum_a |w_a^S - w_a^T| = %s\n", fmt(x$D, digits)))
  if (!is.na(x$d_gap$cohort)) {
    cat(sprintf("  D-gap (largest single-cohort gap): cohort %s, |w^S - w^T| = %s\n",
                formatC(x$d_gap$cohort, format = "g"), fmt(x$d_gap$gap, digits)))
  }

  # ---- precision-weighted aggregate == unweighted stacked TWFE ----
  cat("\nPrecision-weighted aggregate (what the UNWEIGHTED stacked TWFE reports):\n")
  cat(sprintf("  theta_S = sum_a w_a^S * ATT_a           = %s\n",
              fmt(x$precision$weighted_sum, digits)))
  cat(sprintf("  unweighted stacked TWFE coefficient      = %s   [%s]\n",
              fmt(x$precision$twfe, digits),
              .match_tag(x$precision$weighted_sum, x$precision$twfe)))

  # ---- corrective-weighted aggregate == Q-weighted stacked TWFE ----
  cat("\nCorrective-weighted aggregate (the target ATT):\n")
  cat(sprintf("  theta_Q = sum_a w_a^T * ATT_a           = %s\n",
              fmt(x$corrective$weighted_sum, digits)))
  cat(sprintf("  Q-weighted stacked TWFE coefficient      = %s   [%s]\n",
              fmt(x$corrective$twfe, digits),
              .match_tag(x$corrective$weighted_sum, x$corrective$twfe)))

  invisible(x)
}

#' @noRd
fmt <- function(v, digits) formatC(v, format = "f", digits = digits)

#' @noRd
.match_tag <- function(a, b, tol = 1e-6) {
  if (is.na(a) || is.na(b)) return("n/a")
  rel <- abs(a - b) / max(1, abs(b))
  if (rel < tol) "match" else sprintf("diff %.2g", a - b)
}
