# Stata 19 Functions Reference Manual - cosh(x)
test_that("fn cosh: hyperbolic cosine", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cosh(1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, cosh(1))
})

