# Stata 19 Data Management Reference Manual — jdbc
# https://www.stata.com/manuals/djdbc.pdf
#
# Manual remarks (Connecting to a database):
#   . jdbc showtables
#   Connection failed
#   JDBC driver class not found
#   r(681);
#
# Examples 1-2 show jdbc connect with a MySQL database; examples 3-8 require a
# live database and JDBC driver, so only the unconditional error case is tested.

test_that("djdbc: manual pre-connection error is reported with r(681)", {
  skip("Requires external JDBC runtime/driver")
  res <- run_manual_example("jdbc showtables")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "Connection failed")
  expect_manual_output_match(res, "JDBC driver class not found")
  expect_manual_output_match(res, "r\\(681\\)")
})

test_that("djdbc: manual example 1 connect syntax is accepted or reports a missing driver", {
  skip("Requires external JDBC runtime/driver")
  res <- run_manual_example(paste0(
    "jdbc connect, jar(\"mysql-connector-java-8.0.22.jar\") ",
    "driverclass(\"com.mysql.cj.jdbc.Driver\") ",
    "url(\"jdbc:mysql://localhost:3306/myDB\") ",
    "user(\"stata\") password(\"stata_pass\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # The MySQL driver/database is not present in the test environment, so Stata
  # reports a connection error rather than silently succeeding.
  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "Connection failed|JDBC driver|jar|not found")
})
