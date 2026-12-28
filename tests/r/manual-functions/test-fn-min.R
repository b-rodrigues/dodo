# Stata 19 Functions Reference Manual - min(x1,x2,...,xn)
test_that("fn min: minimum value", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(min(2, 5, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

