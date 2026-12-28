# Stata 19 Functions Reference Manual - npnF(df1,df2,f,p)
test_that("fn npnF: noncentrality parameter for F", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(npnF(5, 10, 1.5, 0.3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(np) pf(1.5, 5, 10, ncp = np) - 0.3, c(0, 100), tol = 1e-12)$root, tol = 1e-6)
})

