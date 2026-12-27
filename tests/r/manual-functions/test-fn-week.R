# Stata 19 Functions Reference Manual - week(ed)
test_that("fn week: numeric week of year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(week(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

