# Stata 19 Functions Reference Manual - lniwishartden(df,V,X)
test_that("fn lniwishartden: log inverse Wishart density", {
  res <- run_manual_example(c(
    "matrix V = (1, 0 \\ 0, 1)",
    "matrix X = (1, 0 \\ 0, 1)",
    "display \"RESULT=\" + strofreal(lniwishartden(5, V, X), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_lniwishartden(5, diag(2), diag(2)), tol = 1e-10)
})

