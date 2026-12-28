# Stata 19 Functions Reference Manual - exponentialtail(b,x)
test_that("fn exponentialtail: exponential upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(exponentialtail(2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pexp(1.5, rate = 1/2, lower.tail = FALSE))
})

