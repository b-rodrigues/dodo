# Stata 19 Functions Reference Manual - atan(x)
test_that("fn atan: inverse tangent in radians", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(atan(1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, atan(1))
})

