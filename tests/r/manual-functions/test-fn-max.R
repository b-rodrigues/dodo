# Stata 19 Functions Reference Manual - max(x1,x2,...,xn)
test_that("fn max: maximum value", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(max(2, 5, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 5)
})

