# Stata 19 Functions Reference Manual - igaussian(m,a,x)
test_that("fn igaussian: inverse Gaussian CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(igaussian(2, 3, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_igaussian_cdf(1.5, 2, 3), tol = 1e-7)
})

