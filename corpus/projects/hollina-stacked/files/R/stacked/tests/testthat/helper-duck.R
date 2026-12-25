# Helpers for the duck = TRUE equivalence tests

skip_if_no_duck <- function() {
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")
}

# Both paths must consume literally identical input; a data.frame duck_src
# (duckdb_register) guarantees that.
duck_src_from_df <- function(df) {
  duck_src(as.data.frame(df))
}

# Path-input variant: writes a temporary parquet file
duck_src_from_parquet <- function(df) {
  path <- tempfile(fileext = ".parquet")
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb::duckdb_register(con, "tmp_input", as.data.frame(df))
  DBI::dbExecute(con, sprintf(
    "COPY (SELECT * FROM tmp_input) TO '%s' (FORMAT PARQUET)", path))
  path
}

# Compare an in-memory stack (data.table) with a duck stack, sorted (duck row
# order is unspecified). Counts/flags exact; q_weight to float tolerance.
expect_duck_stack_equal <- function(duck_stack, dt_stack, unit_var, time_var) {
  collected <- duck_collect(duck_stack)

  expect_setequal(names(collected), names(dt_stack))

  # Sort on every shared column except q_weight: micro data can have many
  # rows tied on (sub_exp, unit, time), and q_weight is a deterministic
  # function of the remaining columns, so full-column sorting aligns rows
  sort_cols <- c("sub_exp", unit_var, time_var,
                 setdiff(names(dt_stack), c("sub_exp", unit_var, time_var, "q_weight")))
  data.table::setorderv(collected, sort_cols)
  dt_sorted <- data.table::copy(dt_stack)
  data.table::setorderv(dt_sorted, sort_cols)

  expect_identical(nrow(collected), nrow(dt_sorted))
  expect_equal(as.numeric(collected$sub_exp), as.numeric(dt_sorted$sub_exp))
  expect_equal(as.numeric(collected$event_time), as.numeric(dt_sorted$event_time))
  expect_equal(as.integer(collected$treat), as.integer(dt_sorted$treat))
  expect_equal(as.integer(collected$post), as.integer(dt_sorted$post))
  expect_equal(as.numeric(collected[[time_var]]), as.numeric(dt_sorted[[time_var]]))
  expect_equal(collected$q_weight, dt_sorted$q_weight, tolerance = 1e-8)
  invisible(collected)
}

# Compare fitted models: coefficients, SEs, full vcov, and avg_post_att.
# vcov matrices are compared value-wise (fixest attaches metadata attributes
# like vcov_type/ssc/G that legitimately differ between the two paths).
expect_duck_model_equal <- function(m_duck, m_mem, tolerance = 1e-8) {
  expect_equal(coef(m_duck), coef(m_mem), tolerance = tolerance,
               ignore_attr = TRUE)
  expect_equal(sqrt(diag(vcov(m_duck))), sqrt(diag(vcov(m_mem))),
               tolerance = tolerance, ignore_attr = TRUE)
  expect_equal(as.matrix(vcov(m_duck)), as.matrix(vcov(m_mem)),
               tolerance = tolerance, ignore_attr = TRUE)
  a_d <- attr(m_duck, "avg_post_att")
  a_m <- attr(m_mem, "avg_post_att")
  expect_equal(a_d$estimate, a_m$estimate, tolerance = tolerance)
  expect_equal(a_d$se, a_m$se, tolerance = tolerance)
  invisible(TRUE)
}
