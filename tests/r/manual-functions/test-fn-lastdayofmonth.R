# Stata 19 Functions Reference Manual - lastdayofmonth(ed)
test_that("fn lastdayofmonth: last day of month", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lastdayofmonth(40), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_td('1960-02-29'))
})

