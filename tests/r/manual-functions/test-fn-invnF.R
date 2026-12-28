# Stata 19 Functions Reference Manual - invnF(df1,df2,np,p)
test_that("fn invnF: inverse noncentral F CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invnF(5, 10, 1, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(f) pf(f, 5, 10, ncp = 1) - 0.25, c(0, 100), tol = 1e-12)$root, tol = 1e-7)
})

