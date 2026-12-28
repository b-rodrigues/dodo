# Stata 19 Functions Reference Manual - invnchi2(df,np,p)
test_that("fn invnchi2: inverse noncentral chi-squared CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnchi2(5, 1, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(x) pchisq(x, 5, ncp = 1) - 0.25, c(0, 100), tol = 1e-12)$root, tol = 1e-7)
})

