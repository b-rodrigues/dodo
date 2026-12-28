# Stata 19 Functions Reference Manual - rcauchy(a,b)
test_that("fn rcauchy: Cauchy variate nonmissing", {
  res <- run_manual_example(c(
    "set seed 12345",
    "scalar u = rcauchy(0, 1)",
    "display \"RESULT=\" + strofreal(cond(missing(u) == 0, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

