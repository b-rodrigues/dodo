# Stata 19 Functions Reference Manual - autocode(x,n,x0,x1)
test_that("fn autocode: automatic binning upper bound", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(autocode(2.5, 5, 0, 10), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 4)
})

