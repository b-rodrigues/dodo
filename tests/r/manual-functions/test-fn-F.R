# Stata 19 Functions Reference Manual - F(df1,df2,f)
test_that("fn F: F distribution CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(F(5, 10, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pf(1.5, 5, 10))
})

