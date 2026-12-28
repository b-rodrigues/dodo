# Stata 19 Functions Reference Manual - mindouble()
test_that("fn mindouble: smallest double", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mindouble(), \"%25.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Per StataCorp `help dta`: double minimum nonmissing is -1.fffffffffffffX+3ff (-DBL_MAX).
  expect_fn_number(res, -1.7976931348623157e+308, tol = 1e-12)
})

