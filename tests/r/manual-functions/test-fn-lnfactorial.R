# Stata 19 Functions Reference Manual - lnfactorial(n)
test_that("fn lnfactorial: log factorial", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnfactorial(5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, lgamma(6))
})

