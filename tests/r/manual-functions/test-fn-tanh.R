# Stata 19 Functions Reference Manual - tanh(x)
test_that("fn tanh: hyperbolic tangent", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tanh(1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, tanh(1))
})

