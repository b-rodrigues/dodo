# Stata 19 Functions Reference Manual - lniwishartden(df,V,X)
test_that("fn lniwishartden: log inverse Wishart density", {
  res <- run_manual_example(c(
    "matrix V = (2, 0.5 \\ 0.5, 3)",
    "matrix X = (4, 1 \\ 1, 2)",
    "display \"RESULT=\" + strofreal(lniwishartden(6, V, X), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_lniwishartden(6, matrix(c(2, 0.5, 0.5, 3), 2, 2), matrix(c(4, 1, 1, 2), 2, 2)), tol = 1e-10)
})

