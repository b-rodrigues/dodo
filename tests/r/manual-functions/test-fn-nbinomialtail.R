# Stata 19 Functions Reference Manual - nbinomialtail(n,k,p)
test_that("fn nbinomialtail: negative binomial upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nbinomialtail(5, 2, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nbinomial_tail(5, 2, 0.4))
})

