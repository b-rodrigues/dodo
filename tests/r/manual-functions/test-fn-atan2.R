# Stata 19 Functions Reference Manual - atan2(y,x)
test_that("fn atan2: four-quadrant inverse tangent", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(atan2(1, 1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, atan2(1, 1))
})

