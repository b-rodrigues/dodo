## DuckDB backend for build_stack().
##
## Builds the stacked dataset in a single CREATE TABLE ... AS statement: the
## source is joined to the feasible cohorts on the event window, treated /
## control / post flags come from row-level predicates on the adoption
## column, and Q-weights are window-function shares over the stack. The
## result never enters R memory; build_stack() returns a `stack_duck` handle.

#' @noRd
.build_stack_duck <- function(data, time_var, unit_var, adopt_var,
                              kappa_pre, kappa_post, control_type,
                              nyt_horizon, weight_var, data_type, weight_type,
                              pop_var, duck_output, duck_table_name) {
  .duck_require()

  # v1 support matrix
  if (data_type != "panel") {
    .duck_unsupported("data_type = 'repeated_cross_section'",
                      "The event-time share adjustment will be added in a later version.")
  }
  .validate_kappa(kappa_pre, kappa_post)
  kappa_pre <- as.integer(kappa_pre)
  kappa_post <- as.integer(kappa_post)

  src <- .as_duck_src(data)
  owns_here <- src$owns_con && !inherits(data, "stacked_duck_src")
  con <- src$env$con

  base_sql <- .duck_base_sql(src, time_var, adopt_var)
  types <- .duck_col_types(src)

  # Internal column names must not exist in the source (duck mode cannot
  # overwrite in place)
  conflicts <- intersect(c("sub_exp", "event_time", "treat", "post", "q_weight"),
                         names(types))
  if (length(conflicts) > 0) {
    stop(sprintf(
      paste0("Variable name conflicts detected. The following columns already exist ",
             "in your data: %s\nRename them before using duck = TRUE."),
      paste(conflicts, collapse = ", ")
    ), call. = FALSE)
  }
  if (!unit_var %in% names(types)) {
    stop(sprintf("Column '%s' not found in duck source. Available columns: %s",
                 unit_var, paste(names(types), collapse = ", ")), call. = FALSE)
  }
  if (!is.null(weight_var) && !weight_var %in% names(types)) {
    stop(sprintf("Weight variable '%s' not found in data", weight_var), call. = FALSE)
  }

  # Population weight types: same validations as the in-memory path
  pop_types <- c("population_between", "pop_constant",
                 "pop_total_periods", "pop_period_specific")
  if (weight_type %in% pop_types) {
    if (is.null(pop_var)) {
      stop("'pop_var' is required when weight_type = '", weight_type, "'",
           call. = FALSE)
    }
    if (!pop_var %in% names(types)) {
      stop(sprintf("Population variable '%s' not found in data", pop_var),
           call. = FALSE)
    }
    if (!grepl("^(TINYINT|SMALLINT|INTEGER|BIGINT|HUGEINT|UTINYINT|USMALLINT|UINTEGER|UBIGINT|FLOAT|DOUBLE|DECIMAL)",
               types[[pop_var]])) {
      stop(sprintf("Population variable '%s' must be numeric", pop_var),
           call. = FALSE)
    }
  }

  .duck_check_adopt_constant(con, base_sql, unit_var, adopt_var)

  # For pop_constant, verify that pop_var is constant within each unit
  if (weight_type == "pop_constant") {
    u_probe <- as.character(DBI::dbQuoteIdentifier(con, unit_var))
    p_probe <- as.character(DBI::dbQuoteIdentifier(con, pop_var))
    varies <- DBI::dbGetQuery(con, sprintf(
      "SELECT 1 FROM (%s) GROUP BY %s HAVING COUNT(DISTINCT %s) > 1 LIMIT 1",
      base_sql, u_probe, p_probe
    ))
    if (nrow(varies) > 0) {
      stop("Population variable '", pop_var, "' varies over time within units. ",
           "Use weight_type = 'pop_total_periods' or 'pop_period_specific' for time-varying populations.",
           call. = FALSE)
    }
  }

  t_q <- as.character(DBI::dbQuoteIdentifier(con, time_var))
  a_q <- as.character(DBI::dbQuoteIdentifier(con, adopt_var))

  feas <- .duck_feasible_times(con, base_sql, time_var, adopt_var,
                               kappa_pre, kappa_post)
  if (length(feas$adoption_times) == 0) {
    stop("No treatment adoption times found in data. All values in '",
         adopt_var, "' are NA.", call. = FALSE)
  }
  if (length(feas$feasible) == 0) {
    stop(
      sprintf(
        paste0("No feasible sub-experiments with kappa_pre=%d, kappa_post=%d.\n",
               "Data time range: %s to %s\n",
               "Adoption times: %s\n",
               "Try smaller kappa values."),
        kappa_pre, kappa_post, feas$min_time, feas$max_time,
        paste(feas$adoption_times, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  ctrl <- .duck_control_predicate(control_type, nyt_horizon,
                                  a = sprintf("b.%s", a_q),
                                  focal = "c.focal", kq = kappa_post)

  # Effective row weight for the Q-weight shares (survey weights or 1)
  w <- if (is.null(weight_var)) {
    "1.0"
  } else {
    sprintf("s.%s", as.character(DBI::dbQuoteIdentifier(con, weight_var)))
  }
  pop <- if (is.null(pop_var)) NULL else {
    sprintf("s.%s", as.character(DBI::dbQuoteIdentifier(con, pop_var)))
  }
  # Weighted population product (in-memory: sum(treat * w * pop) etc.)
  wpop <- if (is.null(weight_var)) pop else sprintf("%s * %s", w, pop)

  # (sub-experiment sum) / (stack sum) of a weighted row expression
  share_frac <- function(expr) {
    sprintf(paste0("(CAST(SUM(%s) OVER (PARTITION BY s.sub_exp) AS DOUBLE) / ",
                   "SUM(%s) OVER ())"), expr, expr)
  }

  # Numerator and denominator shares, mirroring .compute_q_weights_panel():
  # control q-weight = base weight * numerator_share / control_share
  if (weight_type == "unit_weights") {
    num_share  <- share_frac(sprintf("s.treat * %s", w))
    ctrl_share <- share_frac(sprintf("(1 - s.treat) * %s", w))
  } else if (weight_type == "population_between") {
    num_share  <- share_frac(sprintf("s.treat * %s", wpop))
    ctrl_share <- share_frac(sprintf("(1 - s.treat) * %s", w))
  } else if (weight_type %in% c("pop_constant", "pop_total_periods",
                                "pop_period_specific")) {
    # Full population weighting: effective shares on both sides
    num_share  <- share_frac(sprintf("s.treat * %s", wpop))
    ctrl_share <- share_frac(sprintf("(1 - s.treat) * %s", wpop))
  } else if (weight_type == "sample_share") {
    num_share  <- share_frac(w)
    ctrl_share <- share_frac(sprintf("(1 - s.treat) * %s", w))
  } else {
    .duck_unsupported(sprintf("weight_type = '%s'", weight_type))
  }

  qweight_expr <- sprintf(
    "CASE WHEN s.treat = 1 THEN %s ELSE %s * (%s / %s) END",
    w, w, num_share, ctrl_share
  )

  # Row-level population multipliers (applied to treated and control alike)
  if (weight_type %in% c("pop_constant", "pop_period_specific")) {
    qweight_expr <- sprintf("(%s) * %s", qweight_expr, pop)
  } else if (weight_type == "pop_total_periods") {
    # pop_ti = sum of pop over the unit's rows within the sub-experiment
    u_q <- as.character(DBI::dbQuoteIdentifier(con, unit_var))
    qweight_expr <- sprintf(
      "(%s) * SUM(%s) OVER (PARTITION BY s.%s, s.sub_exp)",
      qweight_expr, pop, u_q
    )
  }

  n <- .duck_state$counter + 1L
  .duck_state$counter <- n
  table_name <- if (!is.null(duck_table_name)) duck_table_name
                else sprintf("stacked_stack_%d", n)
  table_q <- as.character(DBI::dbQuoteIdentifier(con, table_name))
  # User-named tables persist in the user's database; auto-named ones are
  # temporary and vanish with the connection
  temp_kw <- if (is.null(duck_table_name)) "TEMPORARY " else ""
  create_kw <- if (identical(duck_output, "view")) "VIEW" else "TABLE"

  sql <- sprintf("
    CREATE %s%s %s AS
    WITH base AS (%s),
    cohorts AS (
      SELECT DISTINCT %s AS focal FROM base
      WHERE %s IS NOT NULL
        AND %s - %d >= (SELECT min(%s) FROM base)
        AND %s + %d <= (SELECT max(%s) FROM base)
    ),
    sub AS (
      SELECT b.*,
             c.focal AS sub_exp,
             b.%s - c.focal AS event_time,
             CASE WHEN b.%s = c.focal THEN 1 ELSE 0 END AS treat,
             CASE WHEN b.%s >= c.focal THEN 1 ELSE 0 END AS post
      FROM base b
      JOIN cohorts c
        ON b.%s BETWEEN c.focal - %d AND c.focal + %d
       AND (b.%s = c.focal OR %s)
    ),
    sub_ok AS (
      -- identified sub-experiments only: cohorts lacking treated or control
      -- units carry no identifying variation but would still receive
      -- Q-target mass (see .drop_unidentified_sub_exps in build_stack.R)
      SELECT * FROM sub WHERE sub_exp IN (
        SELECT sub_exp FROM sub
        GROUP BY sub_exp
        HAVING SUM(treat) > 0 AND SUM(1 - treat) > 0
      )
    )
    SELECT s.*, %s AS q_weight FROM sub_ok s
  ", temp_kw, create_kw, table_q, base_sql,
     a_q, a_q, a_q, kappa_pre, t_q, a_q, kappa_post, t_q,
     t_q, a_q, t_q,
     t_q, kappa_pre, kappa_post, a_q, ctrl,
     qweight_expr)

  DBI::dbExecute(con, sql)

  # Warn about feasible sub-experiments dropped for lacking treated or
  # control units (mirrors .drop_unidentified_sub_exps on the memory path)
  kept <- DBI::dbGetQuery(con, sprintf(
    "SELECT DISTINCT sub_exp FROM %s", table_q))$sub_exp
  dropped <- setdiff(feas$feasible, kept)
  if (length(kept) == 0) {
    if (owns_here || src$owns_con) {
      try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    }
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
  if (length(dropped) > 0) {
    warning(
      "Dropped ", length(dropped), " unidentified sub-experiment(s) without ",
      "both treated and control units: ", paste(sort(dropped), collapse = ", "),
      ". Their event-time effects are not identified, and keeping them would ",
      "assign Q-weight mass to cohorts that contribute no information.",
      call. = FALSE
    )
  }

  counts <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n, SUM(treat) AS n_treated FROM %s", table_q))
  event_times <- DBI::dbGetQuery(con, sprintf(
    "SELECT DISTINCT event_time FROM %s ORDER BY 1", table_q))$event_time

  .new_stack_duck(
    env = src$env,
    table = table_q,
    owns_con = owns_here || src$owns_con,
    vars = list(time_var = time_var, unit_var = unit_var,
                adopt_var = adopt_var, weight_var = weight_var),
    params = list(kappa_pre = kappa_pre, kappa_post = kappa_post,
                  control_type = control_type, nyt_horizon = nyt_horizon,
                  data_type = data_type, weight_type = weight_type),
    n_obs = as.numeric(counts$n),
    n_treated = as.numeric(counts$n_treated),
    n_control = as.numeric(counts$n) - as.numeric(counts$n_treated),
    event_times = as.numeric(event_times)
  )
}
