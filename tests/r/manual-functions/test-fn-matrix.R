# Stata 19 Functions Reference Manual - matrix(exp)
test_that("fn matrix: explicit matrix name interpretation", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate x = 5",
    "matrix x = (10)",
    "display \"RESULT=\" + strofreal(matrix(x), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 10)
})

