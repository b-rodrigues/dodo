# Stata 19 Functions Reference Manual - smallestdouble()
test_that("fn smallestdouble: smallest full-precision positive double", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(smallestdouble(), \"%25.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2^-1022)
})

