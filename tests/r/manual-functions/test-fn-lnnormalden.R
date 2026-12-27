# Stata 19 Functions Reference Manual - lnnormalden(z)
test_that("fn lnnormalden: log normal density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnnormalden(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dnorm(0.5, log = TRUE))
})

