# Stata 19 Functions Reference Manual - abs(x)
test_that("fn abs: returns absolute value", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(abs(-2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2.5)
})

