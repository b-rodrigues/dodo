#' Explore Kappa Parameter Trade-offs
#'
#' Helps users understand how different choices of \code{kappa_pre} and
#' \code{kappa_post} affect the sample sizes, number of sub-experiments,
#' and which adoption cohorts are included in the analysis. The output
#' reports statistics that exactly match what \code{\link{build_stack}}
#' would produce for each kappa combination.
#'
#' @param data A data.frame or data.table containing panel data.
#' @param time_var Character. Name of the calendar time column.
#' @param unit_var Character. Name of the unit/group identifier column.
#' @param adopt_var Character. Name of the treatment adoption time column.
#'   Use NA for never-treated units.
#' @param kappa_pre_range Integer vector. Range of kappa_pre values to explore.
#'   Default is 0:5.
#' @param kappa_post_range Integer vector. Range of kappa_post values to
#'   explore. Default is 0:5.
#' @param control_type Character. Type of control groups (same as in
#'   \code{\link{build_stack}}). Default is "both".
#' @param duck Logical. If TRUE, compute the counts inside DuckDB so datasets
#'   larger than memory can be used. `data` may then be a file path/glob
#'   (parquet/csv), a [duck_src()], or a data.frame. Requires the DBI and
#'   duckdb packages. The result is the same small data.table either way.
#' @param nyt_horizon Integer or NULL. When not NULL, restricts not-yet-treated
#'   controls to those adopting within \code{nyt_horizon} periods after the
#'   sub-experiment observation window (same as in \code{\link{build_stack}}).
#'   Default is NULL.
#' @param screen Logical. If TRUE, add design-screen columns measuring the
#'   divergence between the target aggregation weights (treated shares) and
#'   the implicit precision weights of an unweighted stacked regression:
#'   \deqn{D_\kappa = \sum_a | w_a^S - w_a^T |}
#'   where \eqn{w_a^T = m_a^D / \sum_b m_b^D} and
#'   \eqn{w_a^S = S_a / \sum_b S_b} with
#'   \eqn{S_a = m_a^D m_a^C / (m_a^D + m_a^C)}. The cohort masses
#'   \eqn{m_a} follow \code{weight_type} (see below), so the screen is
#'   computed under the same weighting the eventual estimator would use.
#'   \eqn{D_\kappa} is computable from the design alone, before any outcome
#'   data are examined: values near 0 mean the unweighted and Q-weighted
#'   aggregates cannot differ much regardless of treatment effects; large
#'   values mean the unweighted estimate is exposed to effect heterogeneity.
#'   Cohorts with zero treated or zero control mass are excluded from D
#'   (they cannot be estimated) and reported in \code{n_dropped_sub_exp}.
#'   Default FALSE.
#' @param weight_type Character. Only used when \code{screen = TRUE}: which
#'   masses to compute the screen under, matching the \code{weight_type} you
#'   intend to pass to \code{\link{build_stack}}. \code{"unit_weights"}
#'   (default) counts units; \code{"population_between"} and
#'   \code{"pop_constant"} sum a unit-constant \code{pop_var};
#'   \code{"pop_total_periods"} and \code{"pop_period_specific"} sum
#'   \code{pop_var} over all unit-periods in each sub-experiment window;
#'   \code{"sample_share"} counts observations. A design that looks balanced
#'   in unit counts can be badly unbalanced in population masses, so always
#'   screen under the masses your target uses.
#' @param pop_var Character or NULL. Population column, required by the
#'   population-based \code{weight_type} options when \code{screen = TRUE}.
#' @param weight_var Character or NULL. Survey-weight column; when supplied
#'   with \code{screen = TRUE}, masses are sums of \code{weight_var}
#'   (only compatible with \code{weight_type = "unit_weights"}).
#' @param balance Character. Only used when \code{screen = TRUE}.
#'   \code{"as_is"} (default) computes masses over every unit contributing at
#'   least one observation to a sub-experiment window; ,
#'   \code{"complete_window"} restricts to units observed at all
#'   \code{kappa_pre + kappa_post + 1} event times, matching an analysis that
#'   enforces compositional balance. On unbalanced panels the two can differ
#'   substantially -- and can even change which cohorts are estimable.
#'
#' @return A data.table with one row per (kappa_pre, kappa_post) combination,
#'   containing:
#' \describe{
#'   \item{kappa_pre}{Pre-treatment periods}
#'   \item{kappa_post}{Post-treatment periods}
#'   \item{n_sub_exp}{Number of identified sub-experiments: feasible adoption
#'     cohorts with both treated and control observations in the window.
#'     Matches what \code{\link{build_stack}} returns, which drops
#'     unidentified cohorts with a warning.}
#'   \item{n_unidentified_sub_exp}{Feasible cohorts excluded for lacking
#'     treated or control observations (most often late adopters under
#'     \code{control_type = "not_yet_treated"} with a long
#'     \code{kappa_post})}
#'   \item{n_event_times}{Number of event-time periods (kappa_pre + kappa_post + 1)}
#'   \item{n_obs}{Total observations in stacked dataset}
#'   \item{total_treated_obs}{Total treated observations across all periods and
#'     sub-experiments}
#'   \item{total_control_obs}{Total control observations across all periods and
#'     sub-experiments}
#'   \item{avg_treated_per_period}{Average number of treated observations per
#'     event-time period}
#'   \item{avg_control_per_period}{Average number of control observations per
#'     event-time period}
#'   \item{sd_treated_per_period}{Standard deviation of treated observations
#'     across event-time periods (0 for balanced panels)}
#'   \item{sd_control_per_period}{Standard deviation of control observations
#'     across event-time periods (0 for balanced panels)}
#'   \item{adoption_times_str}{Character string listing included adoption times}
#' }
#' When \code{screen = TRUE} the table gains:
#' \describe{
#'   \item{D}{Total-variation divergence between precision and target weights}
#'   \item{n_valid_sub_exp}{Sub-experiments with positive treated and control
#'     mass (the ones D is computed over)}
#'   \item{n_dropped_sub_exp}{Feasible sub-experiments excluded from D for
#'     lack of treated or control mass}
#'   \item{min_control_mass}{Smallest control mass among valid sub-experiments
#'     (fragile-control diagnostic)}
#'   \item{max_treated_share}{Largest target weight \eqn{w_a^T}}
#'   \item{top_gap_cohort}{Adoption time with the largest \eqn{|w_a^S - w_a^T|}}
#' }
#' and carries an attribute \code{cohort_weights}: a data.table with one row
#' per (kappa_pre, kappa_post, adoption cohort) holding the masses and both
#' weight vectors, for inspection when D is large.
#'
#' @details
#' Choosing kappa values involves trade-offs:
#' \itemize{
#'   \item Larger kappa values allow studying longer-term effects but exclude
#'     adoption cohorts near the data boundaries
#'   \item Smaller kappa values include more adoption cohorts but provide
#'     less time to observe treatment effects
#' }
#'
#' The output statistics satisfy the relationship:
#' \code{n_obs = total_treated_obs + total_control_obs}
#'
#' For balanced panels, the following also holds:
#' \code{n_obs = (avg_treated_per_period + avg_control_per_period) * n_event_times}
#'
#' This function helps researchers understand these trade-offs for their
#' specific data before committing to a choice. The statistics reported
#' match exactly what \code{\link{build_stack}} produces, so you can verify:
#' \itemize{
#'   \item \code{n_obs} equals \code{nrow(stack)}
#'   \item \code{total_treated_obs} equals \code{sum(stack$treat == 1)}
#'   \item \code{total_control_obs} equals \code{sum(stack$treat == 0)}
#' }
#'
#' @examples
#' library(data.table)
#'
#' # Create example data
#' dt <- data.table(
#'   state = rep(1:20, each = 15),
#'   year = rep(2005:2019, 20),
#'   adopt_year = rep(c(2010, 2012, 2014, NA), each = 15, length.out = 300),
#'   outcome = rnorm(300)
#' )
#'
#' # Explore trade-offs
#' tradeoffs <- kappa_trade_offs(dt, "year", "state", "adopt_year",
#'                               kappa_pre_range = 0:4,
#'                               kappa_post_range = 0:4)
#' print(tradeoffs)
#'
#' # Verify against build_stack output
#' stack <- build_stack(dt, "year", "state", "adopt_year",
#'                      kappa_pre = 2, kappa_post = 2)
#' row <- tradeoffs[kappa_pre == 2 & kappa_post == 2]
#' stopifnot(row$n_obs == nrow(stack))
#' stopifnot(row$total_treated_obs == sum(stack$treat == 1))
#' stopifnot(row$total_control_obs == sum(stack$treat == 0))
#'
#' # Design screen: can the unweighted and Q-weighted aggregates disagree?
#' screened <- kappa_trade_offs(dt, "year", "state", "adopt_year",
#'                              kappa_pre_range = 0:4,
#'                              kappa_post_range = 0:4,
#'                              screen = TRUE)
#' screened[, .(kappa_pre, kappa_post, D, n_valid_sub_exp, min_control_mass)]
#' # per-cohort masses and weight vectors behind D:
#' attr(screened, "cohort_weights")
#'
#' @seealso \code{\link{build_stack}} for building the stacked dataset
#'   with chosen kappa values.
#'
#' @export
kappa_trade_offs <- function(data,
                             time_var,
                             unit_var,
                             adopt_var,
                             kappa_pre_range = 0:5,
                             kappa_post_range = 0:5,
                             control_type = c("both", "never_treated",
                                              "not_yet_treated"),
                             nyt_horizon = NULL,
                             duck = FALSE,
                             screen = FALSE,
                             weight_type = c("unit_weights",
                                             "population_between",
                                             "pop_constant",
                                             "pop_total_periods",
                                             "pop_period_specific",
                                             "sample_share"),
                             pop_var = NULL,
                             weight_var = NULL,
                             balance = c("as_is", "complete_window")) {

  control_type <- match.arg(control_type)
  weight_type <- match.arg(weight_type)
  balance <- match.arg(balance)
  .validate_screen_args(screen, weight_type, pop_var, weight_var)

  # Validate nyt_horizon
  .validate_nyt_horizon(nyt_horizon, control_type)

  # DuckDB (larger-than-memory) path: counts are computed inside DuckDB and
  # only the small summary table is returned
  if (isTRUE(duck) || inherits(data, "stacked_duck_src")) {
    return(.kappa_trade_offs_duck(
      data = data, time_var = time_var, unit_var = unit_var,
      adopt_var = adopt_var, kappa_pre_range = kappa_pre_range,
      kappa_post_range = kappa_post_range, control_type = control_type,
      nyt_horizon = nyt_horizon, screen = screen, weight_type = weight_type,
      pop_var = pop_var, weight_var = weight_var, balance = balance
    ))
  }

  # Basic validation
  if (!inherits(data, "data.frame")) {
    stop("'data' must be a data.frame or data.table", call. = FALSE)
  }

  screen_cols <- c(
    if (isTRUE(screen) && !is.null(pop_var)) pop_var,
    if (isTRUE(screen) && !is.null(weight_var)) weight_var
  )
  .validate_columns(
    data,
    c(time_var, unit_var, adopt_var, screen_cols),
    c("time_var", "unit_var", "adopt_var",
      rep("screen variable", length(screen_cols)))
  )

  # Convert to data.table
  dt <- data.table::as.data.table(data)

  # Normalize time variables to numeric (converts Date/POSIXt to numeric)
  .normalize_time_var(dt, time_var)
  .normalize_time_var(dt, adopt_var)

  # Get time range and adoption times
  min_time <- min(dt[[time_var]], na.rm = TRUE)
  max_time <- max(dt[[time_var]], na.rm = TRUE)

  adoption_times <- unique(dt[[adopt_var]])
  adoption_times <- sort(adoption_times[!is.na(adoption_times)])

  if (length(adoption_times) == 0) {
    stop("No treatment adoption times found in data", call. = FALSE)
  }

  # Create grid of kappa combinations
  grid <- data.table::CJ(
    kappa_pre = as.integer(kappa_pre_range),
    kappa_post = as.integer(kappa_post_range)
  )

  # Per-cell cohort-mass accumulator for the design screen
  screen_acc <- if (isTRUE(screen)) vector("list", nrow(grid)) else NULL

  # For each combination, compute statistics
  results <- lapply(seq_len(nrow(grid)), function(i) {
    kp <- grid$kappa_pre[i]
    kq <- grid$kappa_post[i]

    # Find feasible adoption times
    feasible <- adoption_times[
      adoption_times - kp >= min_time &
      adoption_times + kq <= max_time
    ]

    # Compute n_event_times for this kappa combination
    n_event_times <- kp + kq + 1L

    if (length(feasible) == 0) {
      return(data.table::data.table(
        kappa_pre = kp,
        kappa_post = kq,
        n_sub_exp = 0L,
        n_unidentified_sub_exp = 0L,
        n_event_times = n_event_times,
        n_obs = 0L,
        total_treated_obs = 0L,
        total_control_obs = 0L,
        avg_treated_per_period = 0,
        avg_control_per_period = 0,
        sd_treated_per_period = 0,
        sd_control_per_period = 0,
        adoption_times_str = ""
      ))
    }

    # Initialize accumulators for treated/control counts by event-time
    treated_by_event_time <- integer(n_event_times)
    control_by_event_time <- integer(n_event_times)
    event_time_labels <- seq(-kp, kq)
    n_obs <- 0L
    unidentified <- numeric(0)
    cohort_masses <- if (isTRUE(screen)) vector("list", length(feasible))

    # Loop through each sub-experiment (focal adoption time)
    for (focal_time in feasible) {
      # Define time window for this sub-experiment
      time_start <- focal_time - kp
      time_end <- focal_time + kq

      # Treated units for this sub-experiment (those adopting at focal_time)
      treated_for_focal <- unique(dt[get(adopt_var) == focal_time, get(unit_var)])

      # Control units for this sub-experiment (depends on control_type)
      nyt_lower <- focal_time + kq
      if (control_type == "never_treated") {
        control_for_focal <- unique(dt[is.na(get(adopt_var)), get(unit_var)])
      } else if (control_type == "not_yet_treated") {
        if (is.null(nyt_horizon)) {
          control_for_focal <- unique(dt[
            !is.na(get(adopt_var)) & get(adopt_var) > nyt_lower,
            get(unit_var)
          ])
        } else {
          control_for_focal <- unique(dt[
            !is.na(get(adopt_var)) &
            get(adopt_var) > nyt_lower &
            get(adopt_var) <= nyt_lower + nyt_horizon,
            get(unit_var)
          ])
        }
      } else {
        # Both
        if (is.null(nyt_horizon)) {
          control_for_focal <- unique(dt[
            is.na(get(adopt_var)) |
            (!is.na(get(adopt_var)) & get(adopt_var) > nyt_lower),
            get(unit_var)
          ])
        } else {
          control_for_focal <- unique(dt[
            is.na(get(adopt_var)) |
            (!is.na(get(adopt_var)) &
             get(adopt_var) > nyt_lower &
             get(adopt_var) <= nyt_lower + nyt_horizon),
            get(unit_var)
          ])
        }
      }

      # Window subset for this sub-experiment (n_obs and, if requested,
      # the design-screen cohort masses come from the same subset)
      dtw <- dt[
        get(unit_var) %in% c(treated_for_focal, control_for_focal) &
        get(time_var) >= time_start &
        get(time_var) <= time_end
      ]

      # Skip unidentified sub-experiments (no treated or no control
      # observations in the window), mirroring build_stack(), which drops
      # them with a warning before computing Q-weights
      n_treat_rows <- dtw[get(unit_var) %in% treated_for_focal, .N]
      n_ctrl_rows <- nrow(dtw) - n_treat_rows
      if (n_treat_rows == 0L || n_ctrl_rows == 0L) {
        unidentified <- c(unidentified, focal_time)
        next
      }

      n_obs <- n_obs + nrow(dtw)

      if (isTRUE(screen)) {
        cohort_masses[[match(focal_time, feasible)]] <-
          .kappa_screen_cohort_masses(
            dtw, unit_var, time_var, treated_for_focal, focal_time,
            weight_type, pop_var, weight_var, balance, n_event_times
          )
      }

      # Count treated/control by event_time for this sub-experiment
      for (e_idx in seq_along(event_time_labels)) {
        calendar_time <- focal_time + event_time_labels[e_idx]

        # Treated obs at this event_time in this sub-experiment
        treated_by_event_time[e_idx] <- treated_by_event_time[e_idx] +
          dt[get(unit_var) %in% treated_for_focal &
             get(time_var) == calendar_time, .N]

        # Control obs at this event_time in this sub-experiment
        control_by_event_time[e_idx] <- control_by_event_time[e_idx] +
          dt[get(unit_var) %in% control_for_focal &
             get(time_var) == calendar_time, .N]
      }
    }

    # Compute summary statistics from per-event-time counts
    total_treated_obs <- sum(treated_by_event_time)
    total_control_obs <- sum(control_by_event_time)
    avg_treated_per_period <- mean(treated_by_event_time)
    avg_control_per_period <- mean(control_by_event_time)

    # sd() returns NA for length-1 vectors; use 0 for single event-time
    if (n_event_times > 1L) {
      sd_treated_per_period <- stats::sd(treated_by_event_time)
      sd_control_per_period <- stats::sd(control_by_event_time)
    } else {
      sd_treated_per_period <- 0
      sd_control_per_period <- 0
    }

    if (isTRUE(screen)) {
      cm <- data.table::rbindlist(cohort_masses)
      cm[, `:=`(kappa_pre = kp, kappa_post = kq)]
      screen_acc[[i]] <<- cm
    }

    data.table::data.table(
      kappa_pre = kp,
      kappa_post = kq,
      n_sub_exp = length(feasible) - length(unidentified),
      n_unidentified_sub_exp = length(unidentified),
      n_event_times = n_event_times,
      n_obs = n_obs,
      total_treated_obs = total_treated_obs,
      total_control_obs = total_control_obs,
      avg_treated_per_period = round(avg_treated_per_period, 2),
      avg_control_per_period = round(avg_control_per_period, 2),
      sd_treated_per_period = round(sd_treated_per_period, 2),
      sd_control_per_period = round(sd_control_per_period, 2),
      adoption_times_str = paste(setdiff(feasible, unidentified), collapse = ", ")
    )
  })

  result <- data.table::rbindlist(results)

  if (isTRUE(screen)) {
    result <- .kappa_screen_finalize(result, screen_acc)
  }

  return(result)
}

#' Validate the design-screen arguments
#' @noRd
.validate_screen_args <- function(screen, weight_type, pop_var, weight_var) {
  if (!isTRUE(screen)) {
    return(invisible(NULL))
  }
  pop_types <- c("population_between", "pop_constant",
                 "pop_total_periods", "pop_period_specific")
  if (weight_type %in% pop_types && is.null(pop_var)) {
    stop("weight_type = \"", weight_type, "\" requires pop_var",
         call. = FALSE)
  }
  if (!is.null(weight_var) && weight_type != "unit_weights") {
    stop("weight_var can only be combined with weight_type = \"unit_weights\"",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Cohort masses for the design screen: one row per sub-experiment with the
#' treated and control mass under the requested weight type and balancing.
#' @noRd
.kappa_screen_cohort_masses <- function(dtw, unit_var, time_var,
                                        treated_units, focal_time,
                                        weight_type, pop_var, weight_var,
                                        balance, n_event_times) {
  if (nrow(dtw) == 0) {
    return(data.table::data.table(
      focal = as.numeric(focal_time), m_treated = 0, m_control = 0
    ))
  }
  # Per-unit masses over the window
  mass_expr <- switch(
    weight_type,
    unit_weights = if (is.null(weight_var)) {
      quote(1)
    } else {
      substitute(sum(as.numeric(get(wv))), list(wv = weight_var))
    },
    population_between = ,
    pop_constant = substitute(max(as.numeric(get(pv))), list(pv = pop_var)),
    pop_total_periods = ,
    pop_period_specific = substitute(sum(as.numeric(get(pv))),
                                     list(pv = pop_var)),
    sample_share = quote(as.numeric(.N))
  )
  per_unit <- dtw[, .(
    mass = eval(mass_expr),
    n_times = data.table::uniqueN(get(time_var))
  ), by = c(unit_var)]
  if (balance == "complete_window") {
    per_unit <- per_unit[n_times == n_event_times]
  }
  is_treated <- per_unit[[unit_var]] %in% treated_units
  data.table::data.table(
    focal = as.numeric(focal_time),
    m_treated = sum(per_unit$mass[is_treated]),
    m_control = sum(per_unit$mass[!is_treated])
  )
}

#' Turn accumulated cohort masses into the screen columns + attribute
#' @noRd
.kappa_screen_finalize <- function(result, screen_acc) {
  cohorts <- data.table::rbindlist(Filter(Negate(is.null), screen_acc))
  if (nrow(cohorts) == 0) {
    result[, `:=`(D = NA_real_, n_valid_sub_exp = 0L,
                  n_dropped_sub_exp = n_unidentified_sub_exp,
                  min_control_mass = NA_real_, max_treated_share = NA_real_,
                  top_gap_cohort = NA_real_)]
    data.table::setattr(result, "cohort_weights", cohorts)
    return(result)
  }
  cohorts[, valid := m_treated > 0 & m_control > 0]
  cohorts[, `:=`(w_target = NA_real_, w_precision = NA_real_)]
  cohorts[valid == TRUE, `:=`(
    w_target = m_treated / sum(m_treated),
    w_precision = {
      s <- m_treated * m_control / (m_treated + m_control)
      s / sum(s)
    }
  ), by = .(kappa_pre, kappa_post)]

  summ <- cohorts[, {
    v <- .SD[valid == TRUE]
    gaps <- abs(v$w_precision - v$w_target)
    list(
      D = if (nrow(v) >= 2) sum(gaps) else NA_real_,
      n_valid_sub_exp = nrow(v),
      n_dropped_sub_exp = sum(!valid),
      min_control_mass = if (nrow(v)) min(v$m_control) else NA_real_,
      max_treated_share = if (nrow(v)) max(v$w_target) else NA_real_,
      top_gap_cohort = if (nrow(v) >= 2) v$focal[which.max(gaps)] else NA_real_
    )
  }, by = .(kappa_pre, kappa_post)]

  result <- merge(result, summ, by = c("kappa_pre", "kappa_post"),
                  all.x = TRUE, sort = FALSE)
  result[is.na(n_valid_sub_exp), `:=`(n_valid_sub_exp = 0L,
                                      n_dropped_sub_exp = 0L)]
  # Unidentified cohorts never reach the mass screen (the counting loop skips
  # them, mirroring build_stack), but they are still feasible cohorts excluded
  # from D -- keep n_dropped_sub_exp's accounting complete
  result[, n_dropped_sub_exp := n_dropped_sub_exp + n_unidentified_sub_exp]
  data.table::setcolorder(
    cohorts,
    c("kappa_pre", "kappa_post", "focal", "m_treated", "m_control",
      "valid", "w_target", "w_precision")
  )
  data.table::setattr(result, "cohort_weights", cohorts[])
  result
}
