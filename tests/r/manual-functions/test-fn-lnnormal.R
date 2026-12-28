# Stata 19 Functions Reference Manual - lnnormal(z)
test_that("fn lnnormal: log normal CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnnormal(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pnorm(0.5, log.p = TRUE))
})

