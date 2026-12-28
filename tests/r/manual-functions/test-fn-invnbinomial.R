# Stata 19 Functions Reference Manual - invnbinomial(n,k,q)
test_that("fn invnbinomial: inverse negative binomial CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnbinomial(5, 2, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(p) pnbinom(2, size = 5, prob = p) - 0.25, c(1e-9, 1 - 1e-9), tol = 1e-12)$root, tol = 1e-7)
})

