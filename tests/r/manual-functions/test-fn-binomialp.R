# Stata 19 Functions Reference Manual - binomialp(n,k,p)
test_that("fn binomialp: binomial probability alias", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(binomialp(10, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dbinom(3, 10, 0.4))
})

