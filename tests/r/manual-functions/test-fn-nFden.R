# Stata 19 Functions Reference Manual - nFden(df1,df2,np,f)
test_that("fn nFden: noncentral F density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(nFden(5, 10, 1, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_nFden(5, 10, 1, 1.5), tol = 1e-6)
})

