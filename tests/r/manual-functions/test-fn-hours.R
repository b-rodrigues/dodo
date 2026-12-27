# Stata 19 Functions Reference Manual - hours(ms)
test_that("fn hours: milliseconds to hours", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(hours(7200000), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

