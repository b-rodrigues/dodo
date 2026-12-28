# Stata 19 Functions Reference Manual - nchi2(df,np,x)
test_that("fn nchi2: noncentral chi-squared CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nchi2(5, 1, 2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pchisq(2.5, 5, ncp = 1))
})

