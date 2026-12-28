# Stata 19 Functions Reference Manual - exponentialden(b,x)
test_that("fn exponentialden: exponential density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(exponentialden(2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dexp(1.5, rate = 1/2))
})

