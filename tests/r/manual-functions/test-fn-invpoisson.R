# Stata 19 Functions Reference Manual - invpoisson(k,p)
test_that("fn invpoisson: inverse Poisson CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invpoisson(5, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(m) ppois(5, m) - 0.25, c(0, 100), tol = 1e-12)$root, tol = 1e-7)
})

