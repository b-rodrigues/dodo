## DuckDB backend for kappa_trade_offs().
##
## All counts reduce to COUNT(*) with predicates on the (unit-constant)
## adoption column, so the per-(kappa, cohort, event-time) triple loop of the
## in-memory version collapses to two grouped aggregations over the source.
## Two semantics quirks of the in-memory version are mirrored exactly:
## per-event-time counts match `time == focal + e` while n_obs uses
## `time BETWEEN focal - kp AND focal + kq` (identical on integer-gridded
## panels), and empty event times contribute zeros to the avg/sd columns.

#' @noRd
.kappa_trade_offs_duck <- function(data, time_var, unit_var, adopt_var,
                                   kappa_pre_range, kappa_post_range,
                                   control_type, nyt_horizon,
                                   screen = FALSE,
                                   weight_type = "unit_weights",
                                   pop_var = NULL, weight_var = NULL,
                                   balance = "as_is") {
  .duck_require()

  src <- .as_duck_src(data)
  # Close the connection on exit if this call created it (result is a plain
  # data.table, nothing lazy survives the call)
  if (src$owns_con && !inherits(data, "stacked_duck_src")) {
    on.exit(duck_disconnect(src), add = TRUE)
  }
  con <- src$env$con

  base_sql <- .duck_base_sql(src, time_var, adopt_var)
  .duck_check_adopt_constant(con, base_sql, unit_var, adopt_var)

  t_q <- as.character(DBI::dbQuoteIdentifier(con, time_var))
  a_q <- as.character(DBI::dbQuoteIdentifier(con, adopt_var))

  bounds <- DBI::dbGetQuery(con, sprintf(
    "SELECT min(%s) AS tmin, max(%s) AS tmax FROM (%s)", t_q, t_q, base_sql))
  adoption_times <- DBI::dbGetQuery(con, sprintf(
    "SELECT DISTINCT %s AS a FROM (%s) WHERE %s IS NOT NULL ORDER BY 1",
    a_q, base_sql, a_q))$a

  if (length(adoption_times) == 0) {
    stop("No treatment adoption times found in data", call. = FALSE)
  }

  grid <- data.table::CJ(
    kappa_pre = as.integer(kappa_pre_range),
    kappa_post = as.integer(kappa_post_range)
  )

  # Small helper tables built in R: one row per feasible (kappa, cohort) and
  # one per (kappa, cohort, event-time). The big source table is only touched
  # by the two grouped queries below.
  cohorts <- grid[, {
    feasible <- adoption_times[
      adoption_times - kappa_pre >= bounds$tmin &
      adoption_times + kappa_post <= bounds$tmax
    ]
    if (length(feasible)) list(focal = feasible) else list(focal = numeric(0))
  }, by = .(kappa_pre, kappa_post)]

  missing_combos <- grid[!cohorts, on = c("kappa_pre", "kappa_post")]
  empty_row <- function(dt, n_unident) dt[, .(
    kappa_pre, kappa_post,
    n_sub_exp = 0L,
    n_unidentified_sub_exp = n_unident,
    n_event_times = kappa_pre + kappa_post + 1L,
    n_obs = 0L,
    total_treated_obs = 0L,
    total_control_obs = 0L,
    avg_treated_per_period = 0,
    avg_control_per_period = 0,
    sd_treated_per_period = 0,
    sd_control_per_period = 0,
    adoption_times_str = ""
  )]
  results_empty <- if (nrow(missing_combos) > 0) {
    empty_row(missing_combos, 0L)
  } else {
    NULL
  }

  if (nrow(cohorts) == 0) {
    data.table::setorder(results_empty, kappa_pre, kappa_post)
    return(results_empty[])
  }

  DBI::dbWriteTable(con, "stacked_kt_cohorts", as.data.frame(cohorts),
                    temporary = TRUE, overwrite = TRUE)
  on.exit({
    try(DBI::dbExecute(con, "DROP TABLE IF EXISTS stacked_kt_cohorts"), silent = TRUE)
    try(DBI::dbExecute(con, "DROP TABLE IF EXISTS stacked_kt_etimes"), silent = TRUE)
  }, add = TRUE)

  ctrl_et <- .duck_control_predicate(control_type, nyt_horizon,
                                     a = "b.a", focal = "et.focal", kq = "et.kappa_post")
  ctrl_co <- .duck_control_predicate(control_type, nyt_horizon,
                                     a = "b.a", focal = "c.focal", kq = "c.kappa_post")

  # Identified sub-experiments only (both treated and control rows in the
  # window), mirroring build_stack() and the in-memory kappa_trade_offs(),
  # which skip unidentified cohorts before accumulating any counts
  cohort_rows <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf("
    WITH base AS (SELECT %s AS t, %s AS a FROM (%s))
    SELECT c.kappa_pre, c.kappa_post, c.focal,
           COALESCE(SUM(CASE WHEN b.a = c.focal THEN 1 ELSE 0 END), 0) AS n_treat,
           COALESCE(SUM(CASE WHEN %s THEN 1 ELSE 0 END), 0) AS n_ctrl
    FROM stacked_kt_cohorts c
    LEFT JOIN base b
      ON b.t BETWEEN c.focal - c.kappa_pre AND c.focal + c.kappa_post
    GROUP BY 1, 2, 3
  ", t_q, a_q, base_sql, ctrl_co)))
  identified <- cohort_rows[n_treat > 0 & n_ctrl > 0,
                            .(kappa_pre, kappa_post, focal)]
  data.table::setorder(identified, kappa_pre, kappa_post, focal)
  n_unident <- cohort_rows[, .(n_unidentified_sub_exp =
                                 sum(n_treat == 0 | n_ctrl == 0)),
                           by = .(kappa_pre, kappa_post)]

  # Combos whose feasible cohorts are ALL unidentified get an empty row
  all_unident <- n_unident[!identified, on = c("kappa_pre", "kappa_post")]
  if (nrow(all_unident) > 0) {
    results_empty <- data.table::rbindlist(list(
      results_empty,
      empty_row(all_unident, all_unident$n_unidentified_sub_exp)
    ), use.names = TRUE)
  }

  if (nrow(identified) == 0) {
    data.table::setorder(results_empty, kappa_pre, kappa_post)
    return(results_empty[])
  }

  cohorts <- identified
  DBI::dbWriteTable(con, "stacked_kt_cohorts", as.data.frame(cohorts),
                    temporary = TRUE, overwrite = TRUE)
  etimes <- cohorts[, .(e = seq(-kappa_pre, kappa_post)),
                    by = .(kappa_pre, kappa_post, focal)]
  DBI::dbWriteTable(con, "stacked_kt_etimes", as.data.frame(etimes),
                    temporary = TRUE, overwrite = TRUE)

  # Per-(kappa, event-time) treated/control counts, summed over cohorts.
  # LEFT JOIN keeps empty event times as zero rows (they enter avg/sd).
  per_period <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf("
    WITH base AS (SELECT %s AS t, %s AS a FROM (%s))
    SELECT et.kappa_pre, et.kappa_post, et.e,
           COALESCE(SUM(CASE WHEN b.a = et.focal THEN 1 ELSE 0 END), 0) AS n_treat,
           COALESCE(SUM(CASE WHEN %s THEN 1 ELSE 0 END), 0) AS n_ctrl
    FROM stacked_kt_etimes et
    LEFT JOIN base b ON b.t = et.focal + et.e
    GROUP BY et.kappa_pre, et.kappa_post, et.e
  ", t_q, a_q, base_sql, ctrl_et)))

  # n_obs uses the range filter (any time value inside the window counts)
  nobs <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf("
    WITH base AS (SELECT %s AS t, %s AS a FROM (%s))
    SELECT c.kappa_pre, c.kappa_post, COUNT(b.t) AS n_obs
    FROM stacked_kt_cohorts c
    LEFT JOIN base b
      ON b.t BETWEEN c.focal - c.kappa_pre AND c.focal + c.kappa_post
     AND (b.a = c.focal OR %s)
    GROUP BY c.kappa_pre, c.kappa_post
  ", t_q, a_q, base_sql, ctrl_co)))

  # Assemble per-(kappa) rows in R (tiny data from here on), matching the
  # in-memory accumulator semantics: avg/sd over the full -kp..kq event grid.
  results_feasible <- per_period[, {
    kp <- kappa_pre[1]; kq <- kappa_post[1]
    n_event_times <- kp + kq + 1L
    stopifnot(.N == n_event_times)
    feasible <- cohorts[.(kp, kq), on = c("kappa_pre", "kappa_post"), focal]
    list(
      n_sub_exp = length(feasible),
      n_unidentified_sub_exp = 0L,  # filled from n_unident below
      n_event_times = n_event_times,
      n_obs = 0L,  # filled from nobs below
      total_treated_obs = as.integer(sum(n_treat)),
      total_control_obs = as.integer(sum(n_ctrl)),
      avg_treated_per_period = round(mean(n_treat), 2),
      avg_control_per_period = round(mean(n_ctrl), 2),
      sd_treated_per_period = if (n_event_times > 1L) round(stats::sd(n_treat), 2) else 0,
      sd_control_per_period = if (n_event_times > 1L) round(stats::sd(n_ctrl), 2) else 0,
      adoption_times_str = paste(feasible, collapse = ", ")
    )
  }, by = .(kappa_pre, kappa_post)]

  results_feasible[nobs, n_obs := as.integer(i.n_obs),
                   on = c("kappa_pre", "kappa_post")]
  results_feasible[n_unident,
                   n_unidentified_sub_exp := as.integer(i.n_unidentified_sub_exp),
                   on = c("kappa_pre", "kappa_post")]

  out <- data.table::rbindlist(list(results_feasible, results_empty),
                               use.names = TRUE)
  data.table::setorder(out, kappa_pre, kappa_post)

  if (isTRUE(screen)) {
    cohort_masses <- .kappa_screen_masses_duck(
      con, base_sql, t_q, a_q, unit_var, ctrl_co,
      weight_type, pop_var, weight_var, balance
    )
    # cohorts absent from the join (no rows in window) carry zero mass,
    # matching the in-memory accounting of dropped sub-experiments
    full <- data.table::copy(cohorts)
    data.table::setnames(full, "focal", "focal")
    cohort_masses <- merge(full, cohort_masses,
                           by = c("kappa_pre", "kappa_post", "focal"),
                           all.x = TRUE)
    cohort_masses[is.na(m_treated), m_treated := 0]
    cohort_masses[is.na(m_control), m_control := 0]
    out <- .kappa_screen_finalize(out, list(cohort_masses))
    data.table::setorder(out, kappa_pre, kappa_post)
  }

  out[]
}

#' Per-(kappa, cohort) treated/control masses computed inside DuckDB.
#' One additional grouped aggregation over the base x cohort window join;
#' the per-unit inner GROUP BY supports the complete_window balance filter
#' and the unit-level mass definitions. Returns a small data.table shaped
#' for .kappa_screen_finalize().
#' @noRd
.kappa_screen_masses_duck <- function(con, base_sql, t_q, a_q, unit_var,
                                      ctrl_co, weight_type, pop_var,
                                      weight_var, balance) {
  u_q <- as.character(DBI::dbQuoteIdentifier(con, unit_var))
  extra <- character(0)
  if (!is.null(pop_var)) {
    p_q <- as.character(DBI::dbQuoteIdentifier(con, pop_var))
    extra <- c(extra, sprintf("%s AS p", p_q))
  }
  if (!is.null(weight_var)) {
    w_q <- as.character(DBI::dbQuoteIdentifier(con, weight_var))
    extra <- c(extra, sprintf("%s AS w", w_q))
  }
  base_cols <- paste(c(
    sprintf("%s AS t", t_q), sprintf("%s AS a", a_q),
    sprintf("%s AS u", u_q), extra
  ), collapse = ", ")

  mass_sql <- switch(
    weight_type,
    unit_weights = if (is.null(weight_var)) "1.0"
                   else "SUM(CAST(b.w AS DOUBLE))",
    population_between = ,
    pop_constant = "MAX(CAST(b.p AS DOUBLE))",
    pop_total_periods = ,
    pop_period_specific = "SUM(CAST(b.p AS DOUBLE))",
    sample_share = "CAST(COUNT(*) AS DOUBLE)"
  )
  balance_sql <- if (balance == "complete_window") {
    "WHERE n_times = kappa_pre + kappa_post + 1"
  } else {
    ""
  }

  res <- DBI::dbGetQuery(con, sprintf("
    WITH base AS (SELECT %s FROM (%s)),
    per_unit AS (
      SELECT c.kappa_pre, c.kappa_post, c.focal, b.u,
             MAX(CASE WHEN b.a = c.focal THEN 1 ELSE 0 END) AS is_treat,
             COUNT(DISTINCT b.t) AS n_times,
             %s AS mass
      FROM stacked_kt_cohorts c
      JOIN base b
        ON b.t BETWEEN c.focal - c.kappa_pre AND c.focal + c.kappa_post
       AND (b.a = c.focal OR %s)
      GROUP BY 1, 2, 3, 4
    )
    SELECT kappa_pre, kappa_post, focal,
           SUM(CASE WHEN is_treat = 1 THEN mass ELSE 0 END) AS m_treated,
           SUM(CASE WHEN is_treat = 0 THEN mass ELSE 0 END) AS m_control
    FROM per_unit
    %s
    GROUP BY 1, 2, 3
  ", base_cols, base_sql, mass_sql, ctrl_co, balance_sql))
  data.table::as.data.table(res)
}
