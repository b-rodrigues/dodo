# Stata 19 Functions Reference Manual - rpoisson(m)
test_that("fn rpoisson: Poisson variate nonnegative integer", {
  res <- run_manual_example(c(
    "set seed 12345",
    "display \"RESULT=\" + strofreal(cond(rpoisson(3) >= 0 & floor(rpoisson(3)) == rpoisson(3), 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

