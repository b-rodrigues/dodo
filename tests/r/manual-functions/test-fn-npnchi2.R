# Stata 19 Functions Reference Manual - npnchi2(df,x,p)
test_that("fn npnchi2: noncentrality parameter for chi-squared", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(npnchi2(5, 5.5, 0.3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(np) pchisq(5.5, 5, ncp = np) - 0.3, c(0, 100), tol = 1e-12)$root, tol = 1e-6)
})

