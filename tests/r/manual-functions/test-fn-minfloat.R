# Stata 19 Functions Reference Manual - minfloat()
test_that("fn minfloat: smallest float", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(minfloat(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Per StataCorp `help dta`: float minimum nonmissing is -1.fffffeX+7e (sic).
  expect_fn_number(res, -1.701411733192644e+38, tol = 1e-6)
})

