# Stata 19 Functions Reference Manual - invnchi2tail(df,np,p)
test_that("fn invnchi2tail: inverse noncentral chi-squared upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnchi2tail(5, 1, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(x) pchisq(x, 5, ncp = 1, lower.tail = FALSE) - 0.25, c(0, 100), tol = 1e-12)$root, tol = 1e-7)
})

