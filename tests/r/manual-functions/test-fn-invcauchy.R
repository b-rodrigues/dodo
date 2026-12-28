# Stata 19 Functions Reference Manual - invcauchy(a,b,p)
test_that("fn invcauchy: inverse Cauchy CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invcauchy(0, 1, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qcauchy(0.25, 0, 1))
})

