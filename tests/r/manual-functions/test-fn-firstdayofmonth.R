# Stata 19 Functions Reference Manual - firstdayofmonth(ed)
test_that("fn firstdayofmonth: first day of month", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(firstdayofmonth(40), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # ed=40 is 10feb1960; first day of February 1960 is 01feb1960 (ed=31).
  expect_fn_number(res, 31)
})

