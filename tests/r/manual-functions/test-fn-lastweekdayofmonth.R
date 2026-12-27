# Stata 19 Functions Reference Manual - lastweekdayofmonth(M,Y,d)
test_that("fn lastweekdayofmonth: last weekday of month", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lastweekdayofmonth(2, 2020, \"fri\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_last_weekday_of_month(2, 2020, 'fri'))
})

