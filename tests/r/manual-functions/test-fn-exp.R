# Stata 19 Functions Reference Manual - exp(x)
test_that("fn exp: exponential function", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(exp(1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, exp(1))
})

