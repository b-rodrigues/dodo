# Stata 19 Functions Reference Manual - lncauchyden(a,b,x)
test_that("fn lncauchyden: log Cauchy density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lncauchyden(0, 1, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dcauchy(0.5, 0, 1, log = TRUE))
})

