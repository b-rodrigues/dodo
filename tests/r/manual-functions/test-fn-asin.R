# Stata 19 Functions Reference Manual - asin(x)
test_that("fn asin: inverse sine in radians", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(asin(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, asin(0.5))
})

