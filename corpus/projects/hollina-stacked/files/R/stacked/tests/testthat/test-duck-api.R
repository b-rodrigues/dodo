# duck API: sources, connection lifecycle, collect round-trip

test_that("duck_src accepts parquet paths and produces identical results", {
  skip_if_no_duck()
  data(medicaid)

  path <- duck_src_from_parquet(medicaid)
  src <- duck_src(path)
  expect_s3_class(src, "stacked_duck_src")

  mem <- kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                          kappa_pre_range = 1:2, kappa_post_range = 1:2)
  duck <- kappa_trade_offs(src, "year", "state", "adopt_year",
                           kappa_pre_range = 1:2, kappa_post_range = 1:2)
  expect_equal(as.data.frame(duck), as.data.frame(mem))
  duck_disconnect(src)
})

test_that("duck_src with a user connection leaves the connection open", {
  skip_if_no_duck()
  data(medicaid)

  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  DBI::dbWriteTable(con, "medicaid", as.data.frame(medicaid))

  src <- duck_src(con, table = "medicaid")
  stack <- build_stack(src, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2,
                       duck_table_name = "my_stack")

  # user connection stays open and the named table is queryable directly
  expect_true(DBI::dbIsValid(con))
  n <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM my_stack")$n
  expect_equal(as.numeric(n), stack$n_obs)

  # duck_disconnect must NOT close a user-owned connection
  duck_disconnect(stack)
  expect_true(DBI::dbIsValid(con))
})

test_that("duck_collect round-trips and print works", {
  skip_if_no_duck()
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2, duck = TRUE)

  collected <- duck_collect(stack)
  expect_s3_class(collected, "data.table")
  expect_identical(nrow(collected), as.integer(stack$n_obs))

  limited <- duck_collect(stack, n = 5)
  expect_identical(nrow(limited), 5L)

  expect_output(print(stack), "stack_duck")
  expect_output(print(stack), "kappa_pre=2")

  # as.data.table method
  expect_identical(nrow(data.table::as.data.table(stack)), nrow(collected))

  duck_disconnect(stack)
  expect_error(duck_collect(stack), "closed")
})

test_that("duck_write_parquet writes the stack", {
  skip_if_no_duck()
  data(medicaid)

  stack <- build_stack(medicaid, "year", "state", "adopt_year",
                       kappa_pre = 2, kappa_post = 2, duck = TRUE)
  path <- tempfile(fileext = ".parquet")
  duck_write_parquet(stack, path)
  expect_true(file.exists(path))

  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  n <- DBI::dbGetQuery(con, sprintf(
    "SELECT COUNT(*) AS n FROM read_parquet('%s')", path))$n
  expect_equal(as.numeric(n), stack$n_obs)
  duck_disconnect(stack)
})

test_that("POSIXt time variables error with a helpful message", {
  skip_if_no_duck()

  dt <- data.table::data.table(
    unit = rep(1:4, each = 4),
    stamp = rep(as.POSIXct("2020-01-01", tz = "UTC") + 86400 * (0:3), 4),
    adopt = rep(c(as.POSIXct("2020-01-02", tz = "UTC"), NA), each = 8),
    y = rnorm(16)
  )
  expect_error(
    build_stack(dt, "stamp", "unit", "adopt",
                kappa_pre = 1, kappa_post = 1, duck = TRUE),
    "numeric or Date"
  )
})
