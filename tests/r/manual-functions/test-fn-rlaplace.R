# Stata 19 Functions Reference Manual - rlaplace(m,b)
test_that("fn rlaplace: Laplace variate finite", {
  res <- run_manual_example(c(
    "set seed 12345",
    "display \"RESULT=\" + strofreal(cond(rlaplace(0, 1) > -8e307 & rlaplace(0, 1) < 8e307, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

