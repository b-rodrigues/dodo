## DuckDB backend: input sources, the stack_duck class, and shared helpers.
##
## All duck code lives in R/duck-*.R and is gated behind requireNamespace()
## so DBI/duckdb stay in Suggests.

# Internal state (table name counter)
.duck_state <- new.env(parent = emptyenv())
.duck_state$counter <- 0L

#' @noRd
.duck_require <- function() {
  for (pkg in c("DBI", "duckdb")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("duck = TRUE requires the '", pkg, "' package. ",
           "Install it with: install.packages('", pkg, "')", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' @noRd
.duck_unsupported <- function(what, hint = NULL) {
  msg <- sprintf("%s is not yet supported with duck = TRUE.", what)
  if (!is.null(hint)) msg <- paste0(msg, "\n", hint)
  stop(msg, call. = FALSE)
}

#' Create a DuckDB data source for duck = TRUE
#'
#' Wraps larger-than-memory input for the `duck = TRUE` code paths of
#' [build_stack()] and [kappa_trade_offs()]. Three kinds of input are
#' supported:
#'
#' * A character vector of file paths or globs (`.parquet` or `.csv`). The
#'   package opens (and owns) a DuckDB connection backed by a temporary
#'   database file, so operations can spill to disk.
#' * An existing `DBIConnection` to DuckDB together with `table`, the name of
#'   the table (or view) holding the data. The connection stays owned by the
#'   caller and is never closed by the package.
#' * A `data.frame`, registered as a DuckDB view (mainly useful for testing
#'   the duck paths against the in-memory paths on identical input).
#'
#' @param x Character path(s)/glob(s), a DuckDB `DBIConnection`, or a
#'   data.frame.
#' @param table Character. Required when `x` is a connection: the table name.
#' @param duck_options Named list of DuckDB settings applied to
#'   package-owned connections, e.g. `list(memory_limit = "4GB", threads = 4)`.
#'
#' @return An object of class `stacked_duck_src`.
#'
#' @examples
#' \dontrun{
#' src <- duck_src("panel/*.parquet")
#' kt <- kappa_trade_offs(src, "year", "state", "adopt_year", duck = TRUE)
#' stack <- build_stack(src, "year", "state", "adopt_year",
#'                      kappa_pre = 3, kappa_post = 2, duck = TRUE)
#' model <- stackreg(stack, "outcome", cluster_var = "state")
#' }
#'
#' @references
#' Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
#' Difference-in-Differences. Working Paper.
#'
#' Lal, A., Fischer, A., & Wardrop, M. (2024). Large Scale Longitudinal
#' Experiments: Estimation and Inference. arXiv:2410.09952.
#' \url{https://arxiv.org/abs/2410.09952}
#'
#' The DuckDB backend's architecture follows Grant McDermott's dbreg package
#' (\url{https://github.com/grantmcdermott/dbreg}), which pioneered running
#' regressions inside DuckDB via SQL sufficient statistics.
#'
#' @export
duck_src <- function(x, table = NULL, duck_options = list()) {
  .duck_require()

  env <- new.env(parent = emptyenv())

  if (inherits(x, "DBIConnection")) {
    if (is.null(table) || !is.character(table) || length(table) != 1) {
      stop("When 'x' is a DBI connection, 'table' must name the table holding the data.",
           call. = FALSE)
    }
    env$con <- x
    src <- structure(
      list(env = env, owns_con = FALSE,
           from_sql = as.character(DBI::dbQuoteIdentifier(x, table)),
           source_desc = sprintf("table '%s' (user connection)", table)),
      class = "stacked_duck_src"
    )
    return(src)
  }

  if (is.character(x)) {
    if (length(x) < 1) stop("'x' must contain at least one path.", call. = FALSE)
    con <- .duck_open_con(duck_options)
    env$con <- con
    .duck_register_finalizer(env)
    paths <- paste0("'", gsub("'", "''", path.expand(x)), "'", collapse = ", ")
    if (all(grepl("\\.parquet$", x, ignore.case = TRUE))) {
      from_sql <- sprintf("read_parquet([%s])", paths)
    } else if (all(grepl("\\.csv(\\.gz)?$", x, ignore.case = TRUE))) {
      from_sql <- sprintf("read_csv_auto([%s])", paths)
    } else {
      stop("File input must be .parquet or .csv (optionally .csv.gz); got: ",
           paste(basename(x), collapse = ", "), call. = FALSE)
    }
    return(structure(
      list(env = env, owns_con = TRUE, from_sql = from_sql,
           source_desc = paste(x, collapse = ", ")),
      class = "stacked_duck_src"
    ))
  }

  if (inherits(x, "data.frame")) {
    con <- .duck_open_con(duck_options)
    env$con <- con
    .duck_register_finalizer(env)
    duckdb::duckdb_register(con, "stacked_input", x)
    return(structure(
      list(env = env, owns_con = TRUE, from_sql = "stacked_input",
           source_desc = sprintf("in-memory data.frame (%d rows)", nrow(x))),
      class = "stacked_duck_src"
    ))
  }

  stop("'x' must be file path(s), a DuckDB DBI connection, or a data.frame.",
       call. = FALSE)
}

#' @noRd
.duck_open_con <- function(duck_options = list()) {
  con <- DBI::dbConnect(duckdb::duckdb(dbdir = tempfile(fileext = ".duckdb")))
  for (opt in names(duck_options)) {
    DBI::dbExecute(con, sprintf("SET %s = '%s'", opt, duck_options[[opt]]))
  }
  con
}

#' @noRd
.duck_register_finalizer <- function(env) {
  reg.finalizer(env, function(e) {
    if (!is.null(e$con) && DBI::dbIsValid(e$con)) {
      try(DBI::dbDisconnect(e$con, shutdown = TRUE), silent = TRUE)
    }
  }, onexit = TRUE)
}

#' Coerce build_stack/kappa_trade_offs 'data' input to a duck source
#' @noRd
.as_duck_src <- function(data) {
  if (inherits(data, "stacked_duck_src")) return(data)
  duck_src(data)
}

#' Column types of the source (named character vector, DuckDB type names)
#' @noRd
.duck_col_types <- function(src) {
  probe <- DBI::dbGetQuery(
    src$env$con,
    sprintf("SELECT * FROM %s LIMIT 0", src$from_sql)
  )
  info <- DBI::dbGetQuery(
    src$env$con,
    sprintf("DESCRIBE SELECT * FROM %s", src$from_sql)
  )
  stats::setNames(info$column_type, info$column_name)
}

#' SQL expression that normalizes a time column to numeric, mirroring
#' .normalize_time_var(): numeric passthrough; DATE -> days since 1970-01-01;
#' TIMESTAMP (POSIXt) unsupported in v1.
#' @noRd
.duck_time_expr <- function(colname, coltype, quoted) {
  if (grepl("^(TINYINT|SMALLINT|INTEGER|BIGINT|HUGEINT|UTINYINT|USMALLINT|UINTEGER|UBIGINT|FLOAT|DOUBLE|DECIMAL)", coltype)) {
    return(sprintf("CAST(%s AS DOUBLE)", quoted))
  }
  if (coltype == "DATE") {
    return(sprintf("CAST(datediff('day', DATE '1970-01-01', %s) AS DOUBLE)", quoted))
  }
  if (grepl("^TIMESTAMP", coltype)) {
    .duck_unsupported("POSIXt/timestamp time variables",
                      "Convert the column to numeric or Date before using duck = TRUE.")
  }
  stop(sprintf("Column '%s' has type %s; time/adoption variables must be numeric or Date.",
               colname, coltype), call. = FALSE)
}

#' Base SELECT that exposes the source with normalized time/adopt columns
#' @noRd
.duck_base_sql <- function(src, time_var, adopt_var) {
  con <- src$env$con
  types <- .duck_col_types(src)
  for (v in c(time_var, adopt_var)) {
    if (!v %in% names(types)) {
      stop(sprintf("Column '%s' not found in duck source. Available columns: %s",
                   v, paste(names(types), collapse = ", ")), call. = FALSE)
    }
  }
  t_q <- as.character(DBI::dbQuoteIdentifier(con, time_var))
  a_q <- as.character(DBI::dbQuoteIdentifier(con, adopt_var))
  t_expr <- .duck_time_expr(time_var, types[[time_var]], t_q)
  a_expr <- .duck_time_expr(adopt_var, types[[adopt_var]], a_q)
  sprintf("SELECT * REPLACE (%s AS %s, %s AS %s) FROM %s",
          t_expr, t_q, a_expr, a_q, src$from_sql)
}

#' Control-group predicate on the (normalized) adoption column.
#' `a` and `focal`/`kq` are SQL expressions (possibly qualified references).
#' Mirrors .create_sub_exp(): never = adopt IS NULL; not-yet = adopt > focal
#' + kappa_post (optionally capped at + nyt_horizon); both = union.
#' @noRd
.duck_control_predicate <- function(control_type, nyt_horizon, a, focal, kq) {
  nyt <- sprintf("(%s IS NOT NULL AND %s > %s + %s", a, a, focal, kq)
  if (!is.null(nyt_horizon)) {
    nyt <- sprintf("%s AND %s <= %s + %s + %d", nyt, a, focal, kq, as.integer(nyt_horizon))
  }
  nyt <- paste0(nyt, ")")
  never <- sprintf("(%s IS NULL)", a)
  switch(control_type,
    never_treated = never,
    not_yet_treated = nyt,
    both = sprintf("(%s OR %s)", never, nyt)
  )
}

#' Error if adopt_var varies within unit (duck paths use row-level adoption
#' predicates; kappa_trade_offs' in-memory unit-set semantics only coincide
#' when adoption is constant within unit)
#' @noRd
.duck_check_adopt_constant <- function(con, base_sql, unit_var, adopt_var) {
  u_q <- as.character(DBI::dbQuoteIdentifier(con, unit_var))
  a_q <- as.character(DBI::dbQuoteIdentifier(con, adopt_var))
  bad <- DBI::dbGetQuery(con, sprintf(
    "SELECT %s FROM (%s) GROUP BY %s HAVING COUNT(DISTINCT %s) + MAX(CASE WHEN %s IS NULL THEN 1 ELSE 0 END) > 1 LIMIT 1",
    u_q, base_sql, u_q, a_q, a_q
  ))
  if (nrow(bad) > 0) {
    stop(sprintf(
      paste0("Adoption variable '%s' varies within unit (e.g. unit %s). ",
             "duck = TRUE requires a unit-constant adoption time."),
      adopt_var, bad[[1]][1]
    ), call. = FALSE)
  }
  invisible(TRUE)
}

#' Fetch min/max time and sorted adoption times, and compute feasible cohorts
#' @noRd
.duck_feasible_times <- function(con, base_sql, time_var, adopt_var,
                                 kappa_pre, kappa_post) {
  t_q <- as.character(DBI::dbQuoteIdentifier(con, time_var))
  a_q <- as.character(DBI::dbQuoteIdentifier(con, adopt_var))
  bounds <- DBI::dbGetQuery(con, sprintf(
    "SELECT min(%s) AS tmin, max(%s) AS tmax FROM (%s)", t_q, t_q, base_sql))
  adoption <- DBI::dbGetQuery(con, sprintf(
    "SELECT DISTINCT %s AS a FROM (%s) WHERE %s IS NOT NULL ORDER BY 1",
    a_q, base_sql, a_q))$a
  list(
    min_time = bounds$tmin, max_time = bounds$tmax,
    adoption_times = adoption,
    feasible = adoption[adoption - kappa_pre >= bounds$tmin &
                        adoption + kappa_post <= bounds$tmax]
  )
}

## ---- stack_duck class -------------------------------------------------------

#' @noRd
.new_stack_duck <- function(env, table, owns_con, vars, params,
                            n_obs, n_treated, n_control, event_times) {
  structure(
    list(env = env, table = table, owns_con = owns_con,
         vars = vars, params = params,
         n_obs = n_obs, n_treated = n_treated, n_control = n_control,
         event_times = event_times),
    class = "stack_duck"
  )
}

#' @noRd
.stack_duck_con <- function(x) {
  con <- x$env$con
  if (is.null(con) || !DBI::dbIsValid(con)) {
    stop("The DuckDB connection behind this stack_duck is closed. ",
         "Rebuild the stack with build_stack(duck = TRUE).", call. = FALSE)
  }
  con
}

#' @export
print.stack_duck <- function(x, ...) {
  cat("<stack_duck> DuckDB-backed stacked dataset\n")
  cat(sprintf("  table:      %s%s\n", x$table,
              if (x$owns_con) " (package-owned connection)" else " (user connection)"))
  cat(sprintf("  rows:       %s  (treated %s / control %s)\n",
              format(x$n_obs, big.mark = ","),
              format(x$n_treated, big.mark = ","),
              format(x$n_control, big.mark = ",")))
  cat(sprintf("  event time: %d to %d\n", min(x$event_times), max(x$event_times)))
  cat(sprintf("  params:     kappa_pre=%d, kappa_post=%d, control_type=%s\n",
              x$params$kappa_pre, x$params$kappa_post, x$params$control_type))
  con <- x$env$con
  if (!is.null(con) && DBI::dbIsValid(con)) {
    head_rows <- DBI::dbGetQuery(con, sprintf("SELECT * FROM %s LIMIT 5", x$table))
    cat("  first rows:\n")
    print(utils::head(head_rows))
  } else {
    cat("  (connection closed)\n")
  }
  invisible(x)
}

#' Materialize a stack_duck as a data.table
#'
#' @param x A `stack_duck` from `build_stack(duck = TRUE)`.
#' @param n Maximum number of rows to fetch (default all).
#' @return A data.table.
#' @export
duck_collect <- function(x, n = Inf) {
  stopifnot(inherits(x, "stack_duck"))
  con <- .stack_duck_con(x)
  sql <- sprintf("SELECT * FROM %s", x$table)
  if (is.finite(n)) sql <- sprintf("%s LIMIT %d", sql, as.integer(n))
  if (!is.finite(n) && x$n_obs > 5e7) {
    message(sprintf("Materializing %s rows into memory ...",
                    format(x$n_obs, big.mark = ",")))
  }
  data.table::as.data.table(DBI::dbGetQuery(con, sql))
}

#' @export
as.data.table.stack_duck <- function(x, ...) duck_collect(x)

#' Write a stack_duck to a parquet file
#'
#' @param x A `stack_duck`.
#' @param path Output file path (`.parquet`).
#' @return `path`, invisibly.
#' @export
duck_write_parquet <- function(x, path) {
  stopifnot(inherits(x, "stack_duck"))
  con <- .stack_duck_con(x)
  DBI::dbExecute(con, sprintf(
    "COPY (SELECT * FROM %s) TO '%s' (FORMAT PARQUET)",
    x$table, gsub("'", "''", path.expand(path))
  ))
  invisible(path)
}

#' Close the DuckDB connection behind a stack_duck or duck_src
#'
#' Only closes package-owned connections; user-supplied connections are left
#' open. Package-owned connections are also closed automatically when the
#' object is garbage collected.
#'
#' @param x A `stack_duck` or `stacked_duck_src`.
#' @return `NULL`, invisibly.
#' @export
duck_disconnect <- function(x) {
  stopifnot(inherits(x, c("stack_duck", "stacked_duck_src")))
  owns <- isTRUE(x$owns_con)
  con <- x$env$con
  if (owns && !is.null(con) && DBI::dbIsValid(con)) {
    DBI::dbDisconnect(con, shutdown = TRUE)
    x$env$con <- NULL
  }
  invisible(NULL)
}
