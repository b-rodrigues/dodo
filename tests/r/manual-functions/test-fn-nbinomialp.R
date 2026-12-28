# Stata 19 Functions Reference Manual - nbinomialp(n,k,p)
test_that("fn nbinomialp: negative binomial probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nbinomialp(5, 2, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dnbinom(2, size = 5, prob = 0.4))
})

