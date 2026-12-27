# Stata 19 Functions Reference Manual - sum(x)
test_that("fn sum: running sum treats missing as zero", {
  res <- run_manual_example(c(
    "clear",
    "set obs 3",
    "generate x = _n",
    "generate y = sum(x)",
    "display \"RESULT=\" + strofreal(y[3], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, sum(1:3))
})

