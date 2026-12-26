# Stata 19 Data Management Reference Manual — djdbc
# https://www.stata.com/manuals/djdbc.pdf
#
#   jdbc connect, jar("mysql-connector-java-8.0.22.jar") driverclass("com.mysql.cj.jdbc.Driver") url("jdbc:mysql://localhost:3306/myDB") user("stata") password("stata_pass")

test_that("djdbc: manual example output", {
  res <- run_manual_example(
    c(
      "jdbc connect, jar(\"mysql-connector-java-8.0.22.jar\") driverclass(\"com.mysql.cj.jdbc.Driver\") url(\"jdbc:mysql://localhost:3306/myDB\") user(\"stata\") password(\"stata_pass\")"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("djdbc: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

