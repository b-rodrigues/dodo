#' Build a Stacked Difference-in-Differences Dataset
#'
#' Creates a stacked dataset for difference-in-differences analysis with
#' staggered treatment adoption. The function builds separate sub-experiments
#' for each adoption cohort, includes appropriate clean controls, and computes
#' Q-weights to ensure proper aggregation across sub-experiments.
#'
#' @param data A data.frame or data.table containing panel data with one row
#'   per unit-time observation.
#' @param time_var Character. Name of the column containing calendar time.
#'   Can be numeric, Date, or POSIXt format.
#' @param unit_var Character. Name of the column identifying units or groups.
#' @param adopt_var Character. Name of the column containing the treatment
#'   adoption time for each unit. Can be numeric, Date, or POSIXt format
#'   (must match the type of time_var). Use NA for units that never adopt treatment.
#' @param kappa_pre Non-negative integer. Number of pre-treatment periods
#'   to include in each sub-experiment. Default is 3.
#' @param kappa_post Non-negative integer. Number of post-treatment periods
#'   to include in each sub-experiment. Default is 2.
#' @param control_type Character. Which units serve as controls:
#'   \code{"both"} (default) includes never-treated and not-yet-treated units;
#'   \code{"never_treated"} includes only units with NA adoption time;
#'   \code{"not_yet_treated"} includes only units that adopt after the
#'   sub-experiment window.
#' @param nyt_horizon Integer or NULL. When not NULL, restricts not-yet-treated
#'   controls to those adopting within \code{nyt_horizon} periods after the
#'   sub-experiment observation window. For a sub-experiment with focal adoption
#'   time \code{a} and post-window \code{kappa_post}, not-yet-treated controls
#'   must satisfy \code{adopt_var > a + kappa_post} AND
#'   \code{adopt_var <= a + kappa_post + nyt_horizon}. For example,
#'   \code{nyt_horizon = 1} selects only units adopting exactly one period
#'   after the window; \code{nyt_horizon = 3} selects units adopting 1, 2, or 3
#'   periods after. Default is NULL (no upper bound, all not-yet-treated units
#'   qualify). Cannot be used with \code{control_type = "never_treated"}.
#' @param weight_var Character or NULL. Name of the column containing survey
#'   sampling weights for micro-data applications. Default is NULL.
#' @param data_type Character. Structure of the input data:
#'   \code{"panel"} (default) for longitudinal data where the same units are
#'   observed at multiple time points (e.g., state-year panels, person panels).
#'   Q-weights do not require event-time level adjustment because composition
#'   is constant within sub-experiments.
#'   \code{"repeated_cross_section"} for data where different observations are
#'   sampled at each time period (e.g., annual survey microdata like ACS).
#'   Q-weights include event-time level adjustment to correct for varying
#'   composition across time periods within sub-experiments.
#' @param weight_type Character. Type of Q-weights to compute:
#'   \code{"unit_weights"} (default) weights sub-experiments by share of
#'   treated units;
#'   \code{"population_between"} weights sub-experiments by share of treated
#'   population, but units within each sub-experiment receive equal weight
#'   (requires \code{pop_var});
#'   \code{"pop_constant"} weights sub-experiments by share of treated
#'   population AND weights units within sub-experiments by their population.
#'   Assumes constant population sizes within units over time (Appendix 0,
#'   Constant Population Size case). Use this when the research question
#'   concerns effects on people rather than effects on administrative units
#'   (requires \code{pop_var}). An error is raised if \code{pop_var} varies
#'   within units;
#'   \code{"pop_total_periods"} is similar to \code{"pop_constant"} but allows
#'   time-varying population. Each unit's within-sub-experiment weight is based
#'   on its total population-periods \code{pop_sa = sum_e pop_sae} rather than
#'   the period-specific population, ensuring Q-weights are constant across
#'   event times for a given unit within a sub-experiment (Appendix 0,
#'   Time Varying Population Weights case). Requires \code{pop_var};
#'   \code{"pop_period_specific"} is similar to \code{"pop_constant"} but
#'   allows time-varying population. Uses the period-specific population
#'   \code{pop_sae} directly as the within-sub-experiment weight, so Q-weights
#'   vary across event times within a unit-sub-experiment pair. Use this when
#'   effects should be weighted by the population present in each specific
#'   period. Requires \code{pop_var};
#'   \code{"sample_share"} weights by share of total analytic sample.
#'   The deprecated names \code{"att"} and \code{"pop_time_varying"} are
#'   silently accepted as aliases for \code{"unit_weights"} and
#'   \code{"pop_total_periods"}, respectively.
#' @param pop_var Character or NULL. Name of the column containing population
#'   sizes for each unit. Required when \code{weight_type} is
#'   \code{"population_between"}, \code{"pop_constant"},
#'   \code{"pop_total_periods"}, or \code{"pop_period_specific"}.
#'   Default is NULL.
#' @param copy Logical. If TRUE (default), creates a copy of the input data
#'   before modification. Set to FALSE for memory efficiency with very
#'   large datasets.
#' @param overwrite_conflicts Logical. If FALSE (default), the function
#'   errors when internal column names (sub_exp, event_time, treat, post,
#'   q_weight, and weighting intermediates) already exist in the data. If
#'   TRUE, conflicts are silently overwritten.
#' @param duck Logical. If TRUE, build the stack inside DuckDB so datasets
#'   larger than memory can be used. `data` may then be a file path/glob
#'   (parquet/csv), a [duck_src()], or a data.frame. Returns a `stack_duck`
#'   handle instead of a data.table; pass it to [stackreg()] or
#'   [stack_levels()] as usual, or materialize it with [duck_collect()].
#'   Requires the DBI and duckdb packages. All panel `weight_type` options
#'   (including the population weight types with `pop_var`, and survey
#'   weights via `weight_var`) are supported; repeated cross-sections error
#'   for now.
#' @param duck_output Character, `"table"` (default) or `"view"`. Whether the
#'   duck stack is materialized as a DuckDB table or left as a view (cheaper
#'   to create, recomputed on every scan).
#' @param duck_table_name Character or NULL. Name for the stack table in the
#'   DuckDB database. The default (NULL) uses an auto-generated temporary
#'   table; supply a name to keep a persistent table in a user-provided
#'   connection.
#'
#' @section Input data format:
#' The data must be a long panel: one row per unit x time, with the adoption
#' column repeating the unit's \emph{first} treated period on every row and
#' \code{NA} for never-treated units. Time and adoption must be on the same
#' scale (both integer years, or both \code{Date}s). A minimal example:
#'
#' \preformatted{
#'  state   year  adopt_year  uninsured
#'  "AL"    2011        2014       .143
#'  "AL"    2012        2014       .140   <- adopt_year repeats on every row
#'  "AL"    2013        2014       .137
#'  "AL"    2014        2014       .121   <- first treated year
#'  "AK"    2011          NA       .187   <- never treated: NA, all rows
#'  "AK"    2012          NA       .184
#' }
#'
#' Outcomes must be numeric. Units may be strings or numbers. Integer years
#' work everywhere; \code{Date} columns also work (with \code{duck = TRUE}
#' they are converted to days since 1970-01-01, so \code{kappa} counts days);
#' \code{POSIXt} timestamps are not supported with \code{duck = TRUE}.
#'
#' @section Writing a parquet file:
#' \code{duck = TRUE} reads parquet or csv paths directly (globs like
#' \code{"data/*.parquet"} work). To create a parquet file:
#'
#' \preformatted{
#'  # R (arrow):
#'  arrow::write_parquet(df, "panel.parquet")
#'
#'  # R (duckdb, no arrow needed):
#'  con <- DBI::dbConnect(duckdb::duckdb())
#'  duckdb::duckdb_register(con, "df", df)
#'  DBI::dbExecute(con, "COPY (SELECT * FROM df) TO 'panel.parquet' (FORMAT parquet)")
#'
#'  # Python: df.to_parquet("panel.parquet")
#'  # DuckDB CLI: duckdb -c "COPY (FROM 'panel.csv') TO 'panel.parquet'"
#'  # From Stata, see the stacked Stata package's help (or just point
#'  # the Stata package's parquet() option at an exported csv).
#' }
#'
#' @section What must be installed:
#' The core package needs only \pkg{data.table}. \code{stackreg()} uses
#' \pkg{fixest} when installed (required for \code{fe = "interacted"} and
#' for all \code{duck = TRUE} regressions; \code{lm} fallback otherwise).
#' \code{duck = TRUE} needs the \pkg{DBI} and \pkg{duckdb} R packages;
#' the \pkg{duckdb} package bundles the whole database engine, so there is
#' nothing else to install (no Java, no external DuckDB). \pkg{arrow} is
#' optional (only one of several ways to write parquet).
#'
#' @return A data.table containing the stacked dataset with columns:
#' \describe{
#'   \item{sub_exp}{Integer. Sub-experiment identifier (the adoption time)}
#'   \item{event_time}{Integer. Event time relative to adoption}
#'   \item{treat}{Integer (0/1). Treatment indicator for this sub-experiment}
#'   \item{post}{Integer (0/1). Post-treatment period indicator}
#'   \item{q_weight}{Numeric. Computed Q-weight for weighted regression}
#' }
#' All original columns from \code{data} are preserved.
#'
#' @details
#' The stacked DID method creates separate sub-experiments for each treatment
#' adoption cohort, using units that have not yet adopted (or never adopt) as
#' controls. Observations are aligned by event time rather than calendar time.
#'
#' The Q-weights correct for differential sub-experiment composition and
#' determine the target estimand. Six weighting schemes are available:
#'
#' \strong{Unit weights} (\code{weight_type = "unit_weights"}, default):
#' Weights each sub-experiment by its share of total treated units. For
#' control observations:
#' \deqn{Q = \frac{N_a^{treat} / N^{treat}}{N_a^{control} / N^{control}}}
#'
#' \strong{Population between weights} (\code{weight_type = "population_between"}):
#' Weights each sub-experiment by its share of the treated population, but
#' units within each sub-experiment receive equal weight. For control observations:
#' \deqn{Q = \frac{Pop_a^{treat} / Pop^{treat}}{N_a^{control} / N^{control}}}
#' Requires \code{pop_var} specifying a column with population sizes.
#'
#' \strong{Constant population weights} (\code{weight_type = "pop_constant"}):
#' Full population weighting that weights both between sub-experiments (by
#' treated population share) and within sub-experiments (by unit population).
#' The final weight equals the Q-weight multiplied by the unit's population.
#' This corresponds to the Constant Population Size case in Appendix 0.
#' Use this when the research question concerns effects on people (e.g.,
#' individuals in counties) rather than effects on administrative units
#' (e.g., counties themselves). Requires \code{pop_var}. An error is raised
#' if the population variable varies within units over time; use
#' \code{"pop_total_periods"} or \code{"pop_period_specific"} instead for
#' time-varying populations.
#'
#' \strong{Total-periods population weights}
#' (\code{weight_type = "pop_total_periods"}):
#' A modification of \code{"pop_constant"} for time-varying populations.
#' For each unit \eqn{s} in sub-experiment \eqn{a}, the within-sub-experiment
#' weight is based on total population-periods \eqn{pop_{sa} = \sum_e pop_{sae}}
#' rather than the period-specific population \eqn{pop_{sae}}. This ensures
#' Q-weights are constant across event times for a given unit within a
#' sub-experiment. This corresponds to the Time Varying Population Weights
#' case in Appendix 0. Requires \code{pop_var}.
#'
#' \strong{Period-specific population weights}
#' (\code{weight_type = "pop_period_specific"}):
#' Like \code{"pop_constant"} but allows time-varying population. Uses the
#' period-specific population \eqn{pop_{sae}} directly as the
#' within-sub-experiment weight. Unlike \code{"pop_total_periods"}, Q-weights
#' vary across event times for a given unit within a sub-experiment, reflecting
#' the actual population present in each period. Requires \code{pop_var}.
#'
#' \strong{Sample share weights} (\code{weight_type = "sample_share"}):
#' Weights each sub-experiment by its share of the total analytic sample. For
#' control observations:
#' \deqn{Q = \frac{(N_a^{treat} + N_a^{control}) / N^{total}}{N_a^{control} / N^{control}}}
#'
#' A sub-experiment is considered "feasible" if the kappa window fits within
#' the data's time range. Only feasible sub-experiments are included.
#'
#' Feasible sub-experiments that end up with no eligible control units (or,
#' pathologically, no treated units) are dropped with a warning before
#' Q-weights are computed. Such sub-experiments are not identified -- their
#' rows are fully absorbed by unit-by-sub-experiment and time-by-sub-experiment
#' fixed effects -- but if kept they would still receive Q-target mass and
#' silently shift the Q-weighted aggregate. This arises most often with
#' \code{control_type = "not_yet_treated"} and a long \code{kappa_post}, where
#' the latest cohorts have nobody left to serve as controls.
#'
#' @examples
#' library(data.table)
#'
#' # Create example panel data
#' dt <- data.table(
#'   state = rep(1:10, each = 10),
#'   year = rep(2010:2019, 10),
#'   adopt_year = rep(c(2015, 2016, NA, NA, 2015, 2016, NA, NA, 2017, NA),
#'                    each = 10),
#'   outcome = rnorm(100),
#'   population = rep(c(1000, 5000, 2000, 3000, 1500, 4000, 2500, 3500, 1200, 2800),
#'                    each = 10)
#' )
#'
#' # Build stacked dataset with unit weights (default)
#' stack <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2
#' )
#'
#' # Build with population weights (between sub-experiments only)
#' stack_pop_between <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_type = "population_between",
#'   pop_var = "population"
#' )
#'
#' # Build with full population weights (constant population case)
#' # Use this when you want effects weighted by people, not by units
#' stack_pop_full <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_type = "pop_constant",
#'   pop_var = "population"
#' )
#'
#' # Build with total-periods population weights (time-invariant, for time-varying pop)
#' stack_total <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_type = "pop_total_periods",
#'   pop_var = "population"
#' )
#'
#' # Build with period-specific population weights (weights vary by event time)
#' stack_period <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_type = "pop_period_specific",
#'   pop_var = "population"
#' )
#'
#' # Build with sample share weights
#' stack_ss <- build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 2,
#'   weight_type = "sample_share"
#' )
#'
#' # Restrict not-yet-treated controls to those adopting within 2 periods
#' # after the observation window. Note the warning: the last cohorts have no
#' # later adopters left to serve as controls, so those unidentified
#' # sub-experiments are dropped from the stack.
#' stack_narrow <- suppressWarnings(build_stack(
#'   data = dt,
#'   time_var = "year",
#'   unit_var = "state",
#'   adopt_var = "adopt_year",
#'   kappa_pre = 2,
#'   kappa_post = 1,
#'   control_type = "not_yet_treated",
#'   nyt_horizon = 2
#' ))
#'
#' # View structure
#' head(stack)
#'
#' # Use with your own regression
#' # lm(outcome ~ treat * factor(event_time), data = stack, weights = q_weight)
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper.
#'
#' @seealso \code{\link{stackreg}} for fitting weighted regressions,
#'   \code{\link{stack_plot}} for visualization,
#'   \code{\link{kappa_trade_offs}} for exploring parameter choices,
#'   \code{\link{add_pscore_weights}} for incorporating propensity score weighting.
#'
#' @export
build_stack <- function(data,
                        time_var,
                        unit_var,
                        adopt_var,
                        kappa_pre = 3L,
                        kappa_post = 2L,
                        control_type = c("both", "never_treated", "not_yet_treated"),
                        nyt_horizon = NULL,
                        weight_var = NULL,
                        data_type = c("panel", "repeated_cross_section"),
                        weight_type = c("unit_weights", "att",
                                        "population_between", "pop_constant",
                                        "pop_total_periods", "pop_time_varying",
                                        "pop_period_specific", "sample_share"),
                        pop_var = NULL,
                        copy = TRUE,
                        overwrite_conflicts = FALSE,
                        duck = FALSE,
                        duck_output = c("table", "view"),
                        duck_table_name = NULL) {

  # Match arguments
  control_type <- match.arg(control_type)
  data_type <- match.arg(data_type)
  weight_type <- match.arg(weight_type)

  # Map deprecated names to new names (silently)
  if (weight_type == "att") weight_type <- "unit_weights"
  if (weight_type == "pop_time_varying") weight_type <- "pop_total_periods"

  # DuckDB (larger-than-memory) path: returns a stack_duck handle, the data
  # never enters R memory. `copy` and `overwrite_conflicts` do not apply.
  if (isTRUE(duck) || inherits(data, "stacked_duck_src")) {
    .validate_nyt_horizon(nyt_horizon, control_type)
    return(.build_stack_duck(
      data = data, time_var = time_var, unit_var = unit_var,
      adopt_var = adopt_var, kappa_pre = kappa_pre, kappa_post = kappa_post,
      control_type = control_type, nyt_horizon = nyt_horizon,
      weight_var = weight_var, data_type = data_type,
      weight_type = weight_type, pop_var = pop_var,
      duck_output = match.arg(duck_output),
      duck_table_name = duck_table_name
    ))
  }

  # Validate all inputs
  .validate_build_stack_inputs(
    data, time_var, unit_var, adopt_var,
    kappa_pre, kappa_post, control_type, weight_var,
    nyt_horizon = nyt_horizon
  )

  # Validate data_type
  .validate_data_type(data_type)

  # Validate population weights if needed
  if (weight_type %in% c("population_between", "pop_constant", "pop_total_periods", "pop_period_specific")) {
    if (is.null(pop_var)) {
      stop("'pop_var' is required when weight_type = '", weight_type, "'", call. = FALSE)
    }
    if (!pop_var %in% names(data)) {
      stop(sprintf("Population variable '%s' not found in data", pop_var),
           call. = FALSE)
    }
    if (!is.numeric(data[[pop_var]])) {
      stop(sprintf("Population variable '%s' must be numeric", pop_var),
           call. = FALSE)
    }
  }

  # For pop_constant, verify that pop_var is constant within each unit
  if (weight_type == "pop_constant") {
    pop_check <- data.table::as.data.table(data)[, .(n_unique = data.table::uniqueN(get(pop_var))), by = unit_var]
    if (any(pop_check$n_unique > 1L)) {
      stop("Population variable '", pop_var, "' varies over time within units. ",
           "Use weight_type = 'pop_total_periods' or 'pop_period_specific' for time-varying populations.",
           call. = FALSE)
    }
  }

  # Check for variable name conflicts and handle according to user preferences
  .check_variable_conflicts(
    data = data,
    weight_var = weight_var,
    overwrite_conflicts = overwrite_conflicts
  )

  # Convert to data.table
  if (copy) {
    dt <- data.table::as.data.table(data)
  } else {
    if (!data.table::is.data.table(data)) {
      dt <- data.table::as.data.table(data)
    } else {
      dt <- data
    }
  }

  # Normalize time variables to numeric (converts Date/POSIXt to numeric)
  .normalize_time_var(dt, time_var)
  .normalize_time_var(dt, adopt_var)

  # Get time range
  min_time <- min(dt[[time_var]], na.rm = TRUE)
  max_time <- max(dt[[time_var]], na.rm = TRUE)

  # Get unique adoption times (excluding NA)
  adoption_times <- unique(dt[[adopt_var]])
  adoption_times <- adoption_times[!is.na(adoption_times)]
  adoption_times <- sort(adoption_times)

  if (length(adoption_times) == 0) {
    stop("No treatment adoption times found in data. All values in '",
         adopt_var, "' are NA.", call. = FALSE)
  }

  # Filter to feasible adoption times based on kappa window
  feasible_times <- adoption_times[
    adoption_times - kappa_pre >= min_time &
    adoption_times + kappa_post <= max_time
  ]

  if (length(feasible_times) == 0) {
    stop(
      sprintf(
        paste0("No feasible sub-experiments with kappa_pre=%d, kappa_post=%d.\n",
               "Data time range: %s to %s\n",
               "Adoption times: %s\n",
               "Try smaller kappa values."),
        kappa_pre, kappa_post, min_time, max_time,
        paste(adoption_times, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Build sub-experiments
  sub_exp_list <- lapply(feasible_times, function(focal_time) {
    .create_sub_exp(
      dt = dt,
      time_var = time_var,
      unit_var = unit_var,
      adopt_var = adopt_var,
      focal_time = focal_time,
      kappa_pre = kappa_pre,
      kappa_post = kappa_post,
      control_type = control_type,
      nyt_horizon = nyt_horizon
    )
  })

  # Stack all sub-experiments
  stack <- data.table::rbindlist(sub_exp_list, use.names = TRUE)

  # Drop sub-experiments that lack treated or control units BEFORE computing
  # Q-weights. Such sub-experiments carry no identifying variation (their rows
  # are fully absorbed by unit-by-sub-experiment and time-by-sub-experiment
  # fixed effects), but if kept they would still receive Q-target mass,
  # silently shifting the Q-weighted aggregate toward unidentified cohorts.
  stack <- .drop_unidentified_sub_exps(stack, control_type, kappa_post)

  # Compute Q-weights
  .compute_q_weights(stack, weight_var, data_type, weight_type, pop_var, unit_var)

  # Stamp the design settings on the stack so downstream helpers (e.g.
  # stack_summary) can recover the weighting basis without re-specifying it.
  data.table::setattr(stack, "stacked_meta", list(
    weight_type = weight_type,
    pop_var = pop_var,
    weight_var = weight_var,
    unit_var = unit_var,
    time_var = time_var,
    adopt_var = adopt_var,
    data_type = data_type,
    kappa_pre = kappa_pre,
    kappa_post = kappa_post
  ))

  return(stack)
}


#' Drop sub-experiments without both treated and control units
#'
#' A sub-experiment with no controls (or no treated units) is not identified:
#' its rows are absorbed by the interacted fixed effects and contribute
#' nothing to the event-time coefficients, yet its treated units would still
#' count in the Q-weight target shares. Dropping before Q-weight computation
#' keeps the Q-weighted aggregate a weighted average of identified
#' sub-experiments only.
#'
#' @noRd
.drop_unidentified_sub_exps <- function(stack, control_type, kappa_post) {
  tc <- stack[, .(n_treat = sum(treat == 1L), n_control = sum(treat == 0L)),
              by = sub_exp]
  bad <- tc[n_treat == 0L | n_control == 0L]

  if (nrow(bad) > 0L) {
    if (nrow(bad) == nrow(tc)) {
      hint <- if (control_type == "both") {
        "No usable control units exist at these kappas."
      } else {
        "Try control_type = 'both' or a smaller kappa_post."
      }
      stop(
        "No sub-experiment has both treated and control units (control_type = '",
        control_type, "'). ", hint,
        call. = FALSE
      )
    }
    no_ctrl <- bad[n_control == 0L, sub_exp]
    no_trt <- bad[n_treat == 0L, sub_exp]
    msg <- character(0)
    if (length(no_ctrl) > 0L) {
      msg <- c(msg, paste0(
        "no eligible control units: ", paste(no_ctrl, collapse = ", "),
        if (control_type == "not_yet_treated")
          paste0(" (no unit adopts more than kappa_post = ", kappa_post,
                 " periods after these cohorts; consider control_type = 'both'",
                 " or a smaller kappa_post)")
      ))
    }
    if (length(no_trt) > 0L) {
      msg <- c(msg, paste0("no treated units: ", paste(no_trt, collapse = ", ")))
    }
    warning(
      "Dropped ", nrow(bad), " unidentified sub-experiment(s) with ",
      paste(msg, collapse = "; "),
      ". Their event-time effects are not identified, and keeping them would ",
      "assign Q-weight mass to cohorts that contribute no information.",
      call. = FALSE
    )
    stack <- stack[!sub_exp %in% bad$sub_exp]
  }

  stack
}


#' Create a single sub-experiment
#' @noRd
.create_sub_exp <- function(dt, time_var, unit_var, adopt_var,
                            focal_time, kappa_pre, kappa_post,
                            control_type, nyt_horizon = NULL) {

  # Copy the data to avoid modifying original
  sub_dt <- data.table::copy(dt)

  # Define time window
  time_start <- focal_time - kappa_pre
  time_end <- focal_time + kappa_post

  # Filter to time window
  sub_dt <- sub_dt[get(time_var) >= time_start & get(time_var) <= time_end]

  # Get adoption times for filtering
  adopt_vals <- sub_dt[[adopt_var]]

  # Filter to treated units and clean controls
  is_treated <- adopt_vals == focal_time

  # Not-yet-treated condition: adopt after the observation window
  nyt_lower <- focal_time + kappa_post
  is_nyt <- !is.na(adopt_vals) & adopt_vals > nyt_lower
  if (!is.null(nyt_horizon)) {
    is_nyt <- is_nyt & adopt_vals <= nyt_lower + nyt_horizon
  }

  if (control_type == "both") {
    # Never-treated (NA) or not-yet-treated
    is_control <- is.na(adopt_vals) | is_nyt
  } else if (control_type == "never_treated") {
    # Only never-treated (NA)
    is_control <- is.na(adopt_vals)
  } else {
    # Only not-yet-treated
    is_control <- is_nyt
  }

  sub_dt <- sub_dt[is_treated | is_control]

  if (nrow(sub_dt) == 0) {
    return(NULL)
  }

  # Create indicator variables
  sub_dt[, sub_exp := focal_time]
  sub_dt[, event_time := get(time_var) - focal_time]
  sub_dt[, treat := as.integer(get(adopt_var) == focal_time)]
  sub_dt[is.na(treat), treat := 0L]
  sub_dt[, post := as.integer(get(time_var) >= focal_time)]

  return(sub_dt)
}


#' Compute Q-weights for the stacked dataset
#' @noRd
.compute_q_weights <- function(stack, weight_var = NULL, data_type = "panel",
                                weight_type = "att", pop_var = NULL,
                                unit_var = NULL) {


  # Dispatch based on data_type (not weight_var presence)
  # - panel: No event-time level adjustment (same units at each time)
  # - repeated_cross_section: Event-time level adjustment (different obs each time)
  if (data_type == "repeated_cross_section") {
    .compute_q_weights_rcs(stack, weight_var, weight_type, pop_var, unit_var)
  } else {
    .compute_q_weights_panel(stack, weight_var, weight_type, pop_var, unit_var)
  }

  invisible(stack)
}


#' Compute Q-weights for panel data (no event-time adjustment)
#'
#' For longitudinal panel data where the same units are observed at each time point.
#' Q-weights only aggregate at the sub-experiment level (not sub-experiment x event-time)
#' because unit composition is constant within sub-experiments.
#'
#' @noRd
.compute_q_weights_panel <- function(stack, weight_var = NULL,
                                      weight_type = "att", pop_var = NULL,
                                      unit_var = NULL) {

  # Determine whether to use survey weights for effective counts
  use_survey_weights <- !is.null(weight_var)

  # Treated/control/total counts (survey-weighted if weight_var is provided)
  .add_tc_counts(stack, wcols = weight_var,
                 out_treat = "stack_treat_n", out_control = "stack_control_n",
                 out_total = "stack_total_n")
  .add_tc_counts(stack, wcols = weight_var, by = "sub_exp",
                 out_treat = "sub_treat_n", out_control = "sub_control_n",
                 out_total = "sub_total_n")

  # Compute control share (used for all weight types)
  stack[, sub_control_share := sub_control_n / stack_control_n]

  # Compute numerator share based on weight_type
  if (weight_type == "unit_weights") {
    # Weight by share of treated units
    stack[, sub_numerator_share := sub_treat_n / stack_treat_n]

  } else if (weight_type == "population_between") {
    # Weight by share of treated population (between sub-experiments only)
    .add_tc_counts(stack, wcols = c(weight_var, pop_var),
                   out_treat = "stack_treat_pop")
    .add_tc_counts(stack, wcols = c(weight_var, pop_var), by = "sub_exp",
                   out_treat = "sub_treat_pop")
    stack[, sub_numerator_share := sub_treat_pop / stack_treat_pop]

  } else if (weight_type %in% c("pop_constant", "pop_total_periods", "pop_period_specific")) {
    # Full population weighting: between AND within sub-experiments
    .add_tc_counts(stack, wcols = c(weight_var, pop_var),
                   out_treat = "stack_eff_treat", out_control = "stack_eff_control")
    .add_tc_counts(stack, wcols = c(weight_var, pop_var), by = "sub_exp",
                   out_treat = "sub_eff_treat", out_control = "sub_eff_control")

    # Compute effective shares
    stack[, sub_eff_treat_share := sub_eff_treat / stack_eff_treat]
    stack[, sub_eff_control_share := sub_eff_control / stack_eff_control]

    # For this weight type, we use effective shares for both numerator and denominator
    stack[, sub_numerator_share := sub_eff_treat_share]
    stack[, sub_control_share := sub_eff_control_share]

  } else if (weight_type == "sample_share") {
    # Weight by share of total sample
    stack[, sub_numerator_share := sub_total_n / stack_total_n]
  }

  # Compute Q-weights
  # Treated: weight = 1 (or survey_weight if provided)
  # Control: weight = (sub_numerator_share / sub_control_share) * survey_weight
  if (use_survey_weights) {
    # as.numeric: an integer weight_var would otherwise create an integer
    # q_weight column and silently truncate the control weights below
    stack[, q_weight := as.numeric(get(weight_var))]
    stack[treat == 0L, q_weight := get(weight_var) * sub_numerator_share / sub_control_share]
  } else {
    stack[, q_weight := 1.0]
    stack[treat == 0L, q_weight := sub_numerator_share / sub_control_share]
  }

  # For pop_constant/pop_period_specific: multiply by period-specific population
  if (weight_type %in% c("pop_constant", "pop_period_specific")) {
    stack[, q_weight := q_weight * get(pop_var)]
  }

  # For pop_total_periods: multiply by time-invariant population
  # pop_ti = sum of pop_var over all event times for each (unit, sub_exp)
  if (weight_type == "pop_total_periods") {
    stack[, pop_ti := sum(get(pop_var)), by = c(unit_var, "sub_exp")]
    stack[, q_weight := q_weight * pop_ti]
  }

  # Clean up intermediate columns
  cols_to_remove <- c("stack_treat_n", "stack_control_n", "stack_total_n",
                      "sub_treat_n", "sub_control_n", "sub_total_n",
                      "sub_control_share", "sub_numerator_share")
  if (weight_type == "population_between") {
    cols_to_remove <- c(cols_to_remove, "stack_treat_pop", "sub_treat_pop")
  }
  if (weight_type %in% c("pop_constant", "pop_total_periods", "pop_period_specific")) {
    cols_to_remove <- c(cols_to_remove, "stack_eff_treat", "stack_eff_control",
                        "sub_eff_treat", "sub_eff_control",
                        "sub_eff_treat_share", "sub_eff_control_share")
  }
  if (weight_type == "pop_total_periods") {
    cols_to_remove <- c(cols_to_remove, "pop_ti")
  }
  stack[, (cols_to_remove) := NULL]

  invisible(stack)
}


#' Compute Q-weights for repeated cross-section data (with event-time adjustment)
#'
#' For repeated cross-section data where different observations are sampled at
#' each time period. Q-weights include event-time level adjustment to correct
#' for varying composition across time periods within sub-experiments.
#'
#' @noRd
.compute_q_weights_rcs <- function(stack, weight_var = NULL,
                                    weight_type = "att", pop_var = NULL,
                                    unit_var = NULL) {

  # Determine whether to use survey weights for effective counts
  use_survey_weights <- !is.null(weight_var)

  # Treated/control/total counts (survey-weighted if weight_var is provided)
  # at stack, sub-experiment, event-time, and sub-exp x event-time levels
  .add_tc_counts(stack, wcols = weight_var,
                 out_treat = "stack_rcs_treat_n", out_control = "stack_rcs_control_n",
                 out_total = "stack_rcs_total_n")
  .add_tc_counts(stack, wcols = weight_var, by = "sub_exp",
                 out_treat = "sub_rcs_treat_n", out_control = "sub_rcs_control_n",
                 out_total = "sub_rcs_total_n")
  .add_tc_counts(stack, wcols = weight_var, by = "event_time",
                 out_treat = "stack_rcs_treat_ne", out_control = "stack_rcs_control_ne")
  .add_tc_counts(stack, wcols = weight_var, by = c("sub_exp", "event_time"),
                 out_treat = "sub_rcs_treat_ne", out_control = "sub_rcs_control_ne")

  # Compute event-time shares (denominators for repeated cross-section)
  stack[, sub_rcs_etime_treat_share := sub_rcs_treat_ne / stack_rcs_treat_ne]
  stack[, sub_rcs_etime_control_share := sub_rcs_control_ne / stack_rcs_control_ne]

  # Compute numerator share based on weight_type
  if (weight_type == "unit_weights") {
    # Weight by share of treated units
    stack[, sub_rcs_numerator_share := sub_rcs_treat_n / stack_rcs_treat_n]

  } else if (weight_type %in% c("population_between", "pop_constant", "pop_period_specific")) {
    # Weight by share of treated population
    .add_tc_counts(stack, wcols = c(weight_var, pop_var),
                   out_treat = "stack_rcs_treat_pop")
    .add_tc_counts(stack, wcols = c(weight_var, pop_var), by = "sub_exp",
                   out_treat = "sub_rcs_treat_pop")
    stack[, sub_rcs_numerator_share := sub_rcs_treat_pop / stack_rcs_treat_pop]

  } else if (weight_type == "pop_total_periods") {
    # Weight by share of treated population using time-invariant pop
    # pop_ti = sum of pop_var over all event times for each (unit, sub_exp)
    stack[, pop_ti := sum(get(pop_var)), by = c(unit_var, "sub_exp")]
    .add_tc_counts(stack, wcols = c(weight_var, "pop_ti"),
                   out_treat = "stack_rcs_treat_pop")
    .add_tc_counts(stack, wcols = c(weight_var, "pop_ti"), by = "sub_exp",
                   out_treat = "sub_rcs_treat_pop")
    stack[, sub_rcs_numerator_share := sub_rcs_treat_pop / stack_rcs_treat_pop]

  } else if (weight_type == "sample_share") {
    # Weight by share of total sample
    stack[, sub_rcs_numerator_share := sub_rcs_total_n / stack_rcs_total_n]
  }

  # Compute Q-weights for repeated cross-section
  # Both treated and control get event-time level adjustment
  stack[treat == 1L, q_weight := sub_rcs_numerator_share / sub_rcs_etime_treat_share]
  stack[treat == 0L, q_weight := sub_rcs_numerator_share / sub_rcs_etime_control_share]

  # Multiply by survey weight for final weight (if provided)
  if (use_survey_weights) {
    stack[, q_weight := get(weight_var) * q_weight]
  }

  # For pop_constant/pop_period_specific: multiply by period-specific population
  if (weight_type %in% c("pop_constant", "pop_period_specific")) {
    stack[, q_weight := q_weight * get(pop_var)]
  }

  # For pop_total_periods: multiply by time-invariant population
  if (weight_type == "pop_total_periods") {
    stack[, q_weight := q_weight * pop_ti]
  }

  # Clean up intermediate columns
  cols_to_remove <- c("stack_rcs_treat_n", "stack_rcs_control_n", "stack_rcs_total_n",
                      "sub_rcs_treat_n", "sub_rcs_control_n", "sub_rcs_total_n",
                      "stack_rcs_treat_ne", "stack_rcs_control_ne",
                      "sub_rcs_treat_ne", "sub_rcs_control_ne",
                      "sub_rcs_etime_treat_share", "sub_rcs_etime_control_share",
                      "sub_rcs_numerator_share")
  if (weight_type %in% c("population_between", "pop_constant",
                          "pop_total_periods", "pop_period_specific")) {
    cols_to_remove <- c(cols_to_remove, "stack_rcs_treat_pop", "sub_rcs_treat_pop")
  }
  if (weight_type == "pop_total_periods") {
    cols_to_remove <- c(cols_to_remove, "pop_ti")
  }
  stack[, (cols_to_remove) := NULL]

  invisible(stack)
}


#' Check for variable name conflicts
#' @noRd
.check_variable_conflicts <- function(data, weight_var = NULL,
                                     overwrite_conflicts = FALSE) {

  # Define all variables that will be created
  core_vars <- c("sub_exp", "event_time", "treat", "post", "q_weight")

  # Panel data intermediate variables (no event-time adjustment)
  panel_weight_vars <- c(
    "stack_treat_n", "stack_control_n", "stack_total_n",
    "sub_treat_n", "sub_control_n", "sub_total_n",
    "sub_control_share", "sub_numerator_share"
  )

  # Population weighting variables
  pop_vars <- c(
    "stack_treat_pop", "sub_treat_pop",
    "stack_eff_treat", "stack_eff_control",
    "sub_eff_treat", "sub_eff_control",
    "sub_eff_treat_share", "sub_eff_control_share",
    "pop_ti"
  )

  # Repeated cross-section intermediate variables (with event-time adjustment)
  rcs_weight_vars <- c(
    "stack_rcs_treat_n", "stack_rcs_control_n", "stack_rcs_total_n",
    "sub_rcs_treat_n", "sub_rcs_control_n", "sub_rcs_total_n",
    "stack_rcs_treat_ne", "stack_rcs_control_ne",
    "sub_rcs_treat_ne", "sub_rcs_control_ne",
    "sub_rcs_etime_treat_share", "sub_rcs_etime_control_share",
    "sub_rcs_numerator_share", "stack_rcs_treat_pop", "sub_rcs_treat_pop"
  )

  # All intermediate variables could potentially be created depending on
  # data_type and weight_type choices, so check for all of them
  potential_conflicts <- c(core_vars, panel_weight_vars, pop_vars, rcs_weight_vars)

  # Check for conflicts
  conflicts <- intersect(potential_conflicts, names(data))

  if (length(conflicts) == 0) {
    # No conflicts
    return(invisible(NULL))
  }

  # Conflicts detected
  if (overwrite_conflicts) {
    # User explicitly allowed overwriting, proceed silently
    return(invisible(NULL))
  }

  stop(
    sprintf(
      paste0(
        "Variable name conflicts detected. The following columns already exist in your data:\n",
        "  %s\n\n",
        "These will be overwritten by build_stack(). To proceed:\n",
        "  1. Rename these columns in your input data (recommended)\n",
        "  2. Set overwrite_conflicts = TRUE to proceed anyway"
      ),
      paste(conflicts, collapse = ", ")
    ),
    call. = FALSE
  )
}
