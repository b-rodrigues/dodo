# Stata 19 Functions Reference Manual - mdy(M,D,Y)
test_that("fn mdy: date from month day year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mdy(1, 1, 1960), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

