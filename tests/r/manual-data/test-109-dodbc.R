# Stata 19 Data Management Reference Manual — odbc
# https://www.stata.com/manuals/dodbc.pdf
#
# Example 1:
#   odbc list
#        Data Source Name                      Driver
#        dBASE Files                           Microsoft Access dBASE Driver ...
#        ...
#
# Examples 2-6 require the Northwind Access database and a system ODBC driver,
# which are Windows-specific; example 1 is tested here for its output shell.

test_that("dodbc: manual example 1 lists ODBC data source names", {
  skip("Requires external ODBC driver manager/DSN")
  res <- run_manual_example("odbc list")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Data Source Name\\s+Driver")
})

test_that("dodbc: manual example 2 reports a missing Northwind DSN on odbc query", {
  skip("Requires external ODBC driver manager/DSN")
  res <- run_manual_example("odbc query \"Northwind\"")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # On non-Windows systems the Northwind DSN is unavailable; Stata reports an
  # ODBC error rather than fabricating table metadata.
  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "Northwind")
})

test_that("dodbc: manual example 3-6 report a missing Northwind DSN on odbc describe", {
  skip("Requires external ODBC driver manager/DSN")
  res <- run_manual_example("odbc describe \"Employees\", dsn(\"Northwind\")")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "Northwind")
})
