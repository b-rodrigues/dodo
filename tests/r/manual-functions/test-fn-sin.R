# Stata 19 Functions Reference Manual - sin(x)
test_that("fn sin: sine in radians", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(sin(1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, sin(1))
})

