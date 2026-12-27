# Stata 19 Functions Reference Manual - firstweekdayofmonth(M,Y,d)
test_that("fn firstweekdayofmonth: first weekday of month", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(firstweekdayofmonth(2, 2020, \"mon\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_first_weekday_of_month(2, 2020, 'mon'))
})

