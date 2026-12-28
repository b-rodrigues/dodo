# Stata 19 Functions Reference Manual - nbinomial(n,k,p)
test_that("fn nbinomial: negative binomial CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nbinomial(5, 2, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nbinomial_cdf(5, 2, 0.4))
})

