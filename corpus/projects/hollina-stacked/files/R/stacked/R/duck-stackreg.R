## DuckDB backend for stackreg() (and stack_levels()).
##
## With covariates = NULL the regression is fully saturated in
## (treat, event_time), so the data can be compressed in SQL to one cell per
## [cluster x] treat x event_time carrying (sum w, sum w*y, sum w*y^2, n).
## WLS on the cells reproduces the full-data point estimates exactly, and the
## clustered CR0 meat is identical on cells and rows; only the small-sample
## scaling has to use the true N, which we apply by hand. See the duck
## equivalence tests for the numerical verification against the in-memory fit.
##
## The push-the-regression-into-DuckDB architecture follows Grant McDermott's
## dbreg package (https://github.com/grantmcdermott/dbreg); the compression
## approach is developed formally in Lal, Fischer & Wardrop (2024),
## "Large Scale Longitudinal Experiments" (arXiv:2410.09952).

#' @noRd
.stackreg_duck <- function(stack_data, outcome_var, cluster_var,
                           ref_period, covariates, model = "event_study",
                           by_group = FALSE, fe = "saturated") {
  .duck_require()
  if (fe == "interacted") {
    if (by_group) {
      stop("fe = 'interacted' with by_group = TRUE is not supported on duck stacks",
           call. = FALSE)
    }
    return(.stackreg_duck_interacted(stack_data, outcome_var, cluster_var,
                                     ref_period, covariates, model))
  }
  if (!requireNamespace("fixest", quietly = TRUE)) {
    stop("stackreg() on a duck stack requires the 'fixest' package.",
         call. = FALSE)
  }
  if (!is.null(covariates)) {
    .duck_unsupported("'covariates' in stackreg() on a duck stack",
                      "Covariates break the exact cell compression; collect the stack with duck_collect() or omit covariates.")
  }

  con <- .stack_duck_con(stack_data)
  table_q <- stack_data$table

  cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE %s", table_q))$column_name
  if (!outcome_var %in% cols) {
    stop(sprintf("Outcome variable '%s' not found in data", outcome_var),
         call. = FALSE)
  }
  if (!is.null(cluster_var) && !cluster_var %in% cols) {
    stop(sprintf("Cluster variable '%s' not found in data", cluster_var),
         call. = FALSE)
  }
  if (model == "event_study" && !ref_period %in% stack_data$event_times) {
    stop(sprintf(
      "Reference period %d not found in data. Available event times: %s",
      ref_period, paste(sort(stack_data$event_times), collapse = ", ")
    ), call. = FALSE)
  }

  y_q <- as.character(DBI::dbQuoteIdentifier(con, outcome_var))
  cl_sel <- ""
  cl_filter <- ""
  if (!is.null(cluster_var)) {
    cl_q <- as.character(DBI::dbQuoteIdentifier(con, cluster_var))
    cl_sel <- sprintf("%s, ", cl_q)
    # feols drops observations with a missing cluster; mirror that (a NULL
    # group must not become its own cluster or count toward N)
    n_cl_na <- DBI::dbGetQuery(con, sprintf(
      "SELECT CAST(COUNT(*) AS DOUBLE) AS n FROM %s
       WHERE %s IS NULL AND %s IS NOT NULL
         AND q_weight IS NOT NULL AND q_weight <> 0",
      table_q, cl_q, y_q))$n
    if (n_cl_na > 0) {
      warning(sprintf(
        "%d observation(s) with missing '%s' (cluster) removed, matching the in-memory behavior",
        n_cl_na, cluster_var), call. = FALSE)
    }
    cl_filter <- sprintf(" AND %s IS NOT NULL", cl_q)
  }

  # One cell per [sub_exp x] [cluster x] treat x event_time; the WHERE
  # clause mirrors feols' dropping of rows with missing outcome/weights/
  # cluster and of zero-weight rows. Adding sub_exp to the grouping gives
  # per-cohort compression for free.
  grp_sel <- if (by_group) "sub_exp, " else ""
  cells <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf("
    SELECT %s%streat, event_time,
           SUM(q_weight)                 AS cell_w,
           SUM(q_weight * %s)            AS cell_wy,
           SUM(q_weight * %s * %s)       AS cell_wy2,
           COUNT(*)                      AS cell_n
    FROM %s
    WHERE %s IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0%s
    GROUP BY %s%streat, event_time
  ", grp_sel, cl_sel, y_q, y_q, y_q, table_q, y_q, cl_filter,
     grp_sel, cl_sel)))

  if (!by_group) {
    return(.duck_fit_cells(cells, model, ref_period, cluster_var))
  }

  # Per-timing-group estimation: cohort aggregation weights (treated
  # Q-weight shares) from one query, then one fit per cohort plus the
  # pooled fit from the re-aggregated cells -- all still on tiny data
  weights_dt <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
    "SELECT sub_exp, SUM(q_weight) AS weight FROM %s
     WHERE treat = 1 GROUP BY sub_exp ORDER BY sub_exp", table_q)))
  weights_dt[, weight := weight / sum(weight)]

  attach_att <- function(m) {
    if (model == "att") {
      attr(m, "avg_post_att") <- .compute_static_att(m)
    } else {
      attr(m, "avg_post_att") <- .compute_avg_post_att(m, ref_period)
    }
    m
  }

  models <- lapply(weights_dt$sub_exp, function(g) {
    attach_att(.duck_fit_cells(cells[sub_exp == g][, sub_exp := NULL],
                               model, ref_period, cluster_var))
  })
  names(models) <- as.character(weights_dt$sub_exp)

  group_cols <- setdiff(names(cells), c("sub_exp", "cell_w", "cell_wy",
                                        "cell_wy2", "cell_n"))
  pooled_cells <- cells[, .(cell_w = sum(cell_w), cell_wy = sum(cell_wy),
                            cell_wy2 = sum(cell_wy2), cell_n = sum(cell_n)),
                        by = group_cols]
  pooled <- attach_att(.duck_fit_cells(pooled_cells, model, ref_period,
                                       cluster_var))

  structure(
    list(models = models, pooled = pooled, weights = weights_dt,
         model_type = model, ref_period = ref_period,
         outcome_var = outcome_var),
    class = "stackreg_groups"
  )
}

#' Fit the compressed-cell WLS with exact variance corrections
#' @noRd
.duck_fit_cells <- function(cells, model, ref_period, cluster_var) {
  cells <- data.table::copy(cells)
  cells[, cell_ybar := cell_wy / cell_w]

  # The cells are grouped by treat x event_time, which is finer than any
  # design that is a function of those two, so the same cells support both
  # the event-study and the static (treat x post) model exactly.
  if (model == "att") {
    cells[, post := as.integer(event_time >= 0)]
    fml <- stats::as.formula("cell_ybar ~ treat * post")
  } else {
    fml <- stats::as.formula(
      sprintf("cell_ybar ~ treat * i(event_time, ref = %d)", ref_period)
    )
  }
  cluster_fml <- if (is.null(cluster_var)) NULL else {
    stats::as.formula(paste0("~", cluster_var))
  }

  fit <- fixest::feols(
    fml,
    data = cells,
    weights = cells$cell_w,
    cluster = cluster_fml
  )

  # Rank deficiency does not break the compression: feols drops the same
  # collinear terms on the cells as it would on the full rows (identical
  # design space). Surface it programmatically.
  if (length(fit$collin.var) > 0) {
    warning("collinear term(s) dropped from the duck regression: ",
            paste(fit$collin.var, collapse = ", "), call. = FALSE)
  }

  n_true <- sum(cells$cell_n)
  k <- length(stats::coef(fit))

  if (!is.null(cluster_var)) {
    # CR0 on cells equals CR0 on rows exactly; re-apply fixest's default
    # small-sample scaling G/(G-1) * (N-1)/(N-K) with the TRUE row count
    v0 <- stats::vcov(fit, ssc = fixest::ssc(adj = FALSE, cluster.adj = FALSE))
    g <- data.table::uniqueN(cells[[cluster_var]])
    v <- v0 * (g / (g - 1)) * ((n_true - 1) / (n_true - k))
  } else {
    # iid: sigma^2 (X'WX)^{-1} with the TRUE weighted RSS and TRUE N.
    # Within-cell variance is recovered from sum(w*y^2):
    #   sum_i w_i e_i^2 = wy2 - 2*yhat*wy + yhat^2*w   per cell
    x <- stats::model.matrix(fit)
    yhat <- as.numeric(x %*% stats::coef(fit))
    rss_true <- sum(cells$cell_wy2 - 2 * yhat * cells$cell_wy +
                      yhat^2 * cells$cell_w)
    sigma2 <- rss_true / (n_true - k)
    bread <- solve(crossprod(x * sqrt(cells$cell_w)))
    v <- sigma2 * bread
    dimnames(v) <- list(names(stats::coef(fit)), names(stats::coef(fit)))
  }

  summary(fit, vcov = v)
}

#' @noRd
.stack_levels_duck <- function(stack_data, outcome_var, weight_var = "q_weight",
                               by_group = FALSE) {
  .duck_require()
  con <- .stack_duck_con(stack_data)
  table_q <- stack_data$table

  cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE %s", table_q))$column_name
  for (v in c(outcome_var, weight_var)) {
    if (!v %in% cols) {
      stop(sprintf("Variable '%s' not found in stack_data", v), call. = FALSE)
    }
  }

  y_q <- as.character(DBI::dbQuoteIdentifier(con, outcome_var))
  w_q <- as.character(DBI::dbQuoteIdentifier(con, weight_var))

  grp_sel <- if (by_group) "sub_exp, " else ""
  means_long <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf("
    SELECT %sevent_time, treat,
           SUM(%s * %s) / SUM(%s) AS mean_outcome
    FROM %s
    WHERE %s IS NOT NULL AND %s IS NOT NULL
    GROUP BY %sevent_time, treat
  ", grp_sel, w_q, y_q, w_q, table_q, y_q, w_q, grp_sel)))

  if (by_group) {
    weights_dt <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
      "SELECT sub_exp, SUM(q_weight) AS group_weight FROM %s
       WHERE treat = 1 GROUP BY sub_exp ORDER BY sub_exp", table_q)))
    weights_dt[, group_weight := group_weight / sum(group_weight)]
    treat_means <- means_long[treat == 1, .(sub_exp, event_time,
                                            treat_mean = mean_outcome)]
    control_means <- means_long[treat == 0, .(sub_exp, event_time,
                                              control_mean = mean_outcome)]
    result <- merge(treat_means, control_means,
                    by = c("sub_exp", "event_time"), all = TRUE)
    result <- merge(result, weights_dt, by = "sub_exp")
    data.table::setcolorder(result, c("sub_exp", "group_weight", "event_time"))
    data.table::setorder(result, sub_exp, event_time)
    return(result[])
  }

  treat_col <- paste0("treat_mean_", outcome_var)
  control_col <- paste0("control_mean_", outcome_var)

  treat_means <- means_long[treat == 1, .(event_time, mean_outcome)]
  control_means <- means_long[treat == 0, .(event_time, mean_outcome)]
  data.table::setnames(treat_means, "mean_outcome", treat_col)
  data.table::setnames(control_means, "mean_outcome", control_col)

  result <- merge(treat_means, control_means, by = "event_time", all = TRUE)
  data.table::setorder(result, event_time)
  result[]
}


# ---- fe = "interacted" on duck stacks: FWL demeaning inside DuckDB ---------------
#
# The interacted specification absorbs unit x sub-experiment and event-time x
# sub-experiment fixed effects. Unit-level FEs would defeat compression, but
# they can be partialled out exactly INSIDE the database: with balanced
# windows and q-weights constant within (unit, sub-experiment) -- both
# guaranteed by trimming for the standard weight types -- the FWL projection
# on the unit FEs is plain within-(unit, sub_exp) demeaning of the outcome.
# The demeaned regressors (treatment x event-time interactions, event x
# sub-experiment FEs) are functions of (sub_exp, treat, event_time), so the
# demeaned data compress to those cells. On the cells, regressing the
# demeaned cell means on treat + i(event_time, treat, ref) with
# sub_exp^event_time absorbed reproduces the row-level fixest coefficients
# exactly: the added directions (treat main effect, sub-experiment means)
# are orthogonal to both the demeaned outcome and the demeaned interactions
# in balanced windows. Certified against the in-memory fe = "interacted"
# path in the test suite.
#' @noRd
.stackreg_duck_interacted <- function(stack_data, outcome_var, cluster_var,
                                      ref_period, covariates, model) {
  if (!is.null(covariates)) {
    .duck_unsupported("'covariates' with fe = 'interacted' on a duck stack",
                      "Collect the stack with duck_collect() instead.")
  }
  if (is.null(cluster_var)) {
    stop("fe = 'interacted' on a duck stack requires cluster(); ",
         "group-level clustering is the standard for stacked designs",
         call. = FALSE)
  }
  con <- .stack_duck_con(stack_data)
  table_q <- stack_data$table
  unit_var <- stack_data$vars$unit_var

  cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE %s", table_q))$column_name
  for (v in c(outcome_var, cluster_var, unit_var)) {
    if (!v %in% cols) {
      stop(sprintf("Variable '%s' not found in data", v), call. = FALSE)
    }
  }
  y_q <- as.character(DBI::dbQuoteIdentifier(con, outcome_var))
  u_q <- as.character(DBI::dbQuoteIdentifier(con, unit_var))
  c_q <- as.character(DBI::dbQuoteIdentifier(con, cluster_var))

  # guard 1: q_weight constant within (unit, sub_exp) -- true for
  # unit_weights/att and the population weight types with time-constant
  # populations; time-varying weights break the plain-demeaning FWL step
  bad <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n FROM (SELECT %s, sub_exp FROM %s GROUP BY %s, sub_exp
      HAVING COUNT(DISTINCT q_weight) > 1)", u_q, table_q, u_q))$n
  if (bad > 0) {
    stop("fe = 'interacted' on a duck stack requires q_weights that are ",
         "constant within unit x sub-experiment; this stack's weights vary ",
         "over event time (e.g. pop_period_specific). Use fe = 'saturated' ",
         "or collect the stack.", call. = FALSE)
  }
  # guard 2: each unit belongs to exactly one cluster (the nestedness that
  # licenses fixest's dof convention used below)
  bad <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n FROM (SELECT %s FROM %s GROUP BY %s
      HAVING COUNT(DISTINCT %s) > 1)", u_q, table_q, u_q, c_q))$n
  if (bad > 0) {
    stop("fe = 'interacted' on a duck stack requires units nested within ",
         "clusters (each unit in one cluster)", call. = FALSE)
  }
  # guard 3: balanced windows after missing-data drops (demeaned regressors
  # are cell-constant only when every unit contributes every event time)
  n_et <- length(stack_data$event_times)
  bad <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n FROM (SELECT %s, sub_exp FROM %s
      WHERE %s IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0
      GROUP BY %s, sub_exp HAVING COUNT(*) <> %d)",
    u_q, table_q, y_q, u_q, n_et))$n
  if (bad > 0) {
    stop("fe = 'interacted' on a duck stack requires balanced windows ",
         "(no missing outcomes inside the kappa window); ",
         bad, " unit x sub-experiment window(s) are incomplete", call. = FALSE)
  }

  # demeaned cells: FWL projection on the unit x sub-experiment FEs in SQL
  cells <- data.table::as.data.table(DBI::dbGetQuery(con, sprintf(
    "WITH dm AS (
       SELECT %s AS cl, sub_exp, treat, event_time, q_weight,
              %s - AVG(%s) OVER (PARTITION BY %s, sub_exp) AS ydm
       FROM %s
       WHERE %s IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0
     )
     SELECT cl, sub_exp, treat, event_time,
            SUM(q_weight)             AS cell_w,
            SUM(q_weight * ydm)       AS cell_wy,
            SUM(q_weight * ydm * ydm) AS cell_wy2,
            COUNT(*)                  AS cell_n
     FROM dm GROUP BY cl, sub_exp, treat, event_time",
    c_q, y_q, y_q, u_q, table_q, y_q)))

  cells[, cell_ybar := cell_wy / cell_w]
  if (model == "att") {
    cells[, post := as.integer(event_time >= 0)]
    fml <- stats::as.formula("cell_ybar ~ treat + treat:post | sub_exp^event_time")
  } else {
    fml <- stats::as.formula(sprintf(
      "cell_ybar ~ treat + i(event_time, treat, ref = %d) | sub_exp^event_time",
      ref_period))
  }
  fit <- fixest::feols(fml, data = cells, weights = cells$cell_w,
                       cluster = ~cl)

  # exact vcov: CR0 is identical on cells and rows; rescale with fixest's
  # row-level convention -- K counts the interaction coefficients plus the
  # FULL size of the non-nested event_time^sub_exp fixed effect, while the
  # unit^sub_exp fixed effect (nested in the cluster) is excluded
  # (fixest ssc default fixef.K = "nested"; verified empirically).
  n_true <- sum(cells$cell_n)
  n_esub <- data.table::uniqueN(cells[, .(sub_exp, event_time)])
  is_int <- grepl("event_time::|:post", names(stats::coef(fit)))
  k_target <- sum(is_int) + n_esub
  v0 <- stats::vcov(fit, ssc = fixest::ssc(adj = FALSE, cluster.adj = FALSE))
  g <- data.table::uniqueN(cells$cl)
  v <- v0 * (g / (g - 1)) * ((n_true - 1) / (n_true - k_target))

  summary(fit, vcov = v)
}
