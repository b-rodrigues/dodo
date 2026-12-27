# Stata 19 Functions Reference Manual - maxdouble()
test_that("fn maxdouble: largest double", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(maxdouble(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 8.98846567431158e+307, tol = 1e-12)
})

