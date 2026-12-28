# Stata 19 Functions Reference Manual - strofreal(n,s)
test_that("fn strofreal: format number as string", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strofreal(4, \"%9.2f\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "4.00")
})

