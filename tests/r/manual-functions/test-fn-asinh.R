# Stata 19 Functions Reference Manual - asinh(x)
test_that("fn asinh: inverse hyperbolic sine", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(asinh(2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, asinh(2))
})

