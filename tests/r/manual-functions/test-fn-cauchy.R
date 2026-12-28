# Stata 19 Functions Reference Manual - cauchy(a,b,x)
test_that("fn cauchy: Cauchy CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cauchy(0, 1, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pcauchy(0.5, 0, 1))
})

