# Stata 19 Functions Reference Manual - expm1(x)
test_that("fn expm1: exp(x)-1 with precision", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(expm1(1e-6), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, expm1(1e-6))
})

