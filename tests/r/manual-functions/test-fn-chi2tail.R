# Stata 19 Functions Reference Manual - chi2tail(df,x)
test_that("fn chi2tail: chi-squared upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(chi2tail(5, 2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pchisq(2.5, 5, lower.tail = FALSE))
})

