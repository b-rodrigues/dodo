# Stata 19 Functions Reference Manual - exponential(b,x)
test_that("fn exponential: exponential CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(exponential(2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pexp(1.5, rate = 1/2))
})

