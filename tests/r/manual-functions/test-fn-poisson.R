# Stata 19 Functions Reference Manual - poisson(m,k)
test_that("fn poisson: Poisson CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(poisson(3, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, ppois(2, 3))
})

