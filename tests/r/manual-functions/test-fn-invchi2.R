# Stata 19 Functions Reference Manual - invchi2(df,p)
test_that("fn invchi2: inverse chi-squared CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invchi2(5, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qchisq(0.25, 5))
})

