# Stata 19 Functions Reference Manual - lnmvnormalden(M,V,X)
test_that("fn lnmvnormalden: log multivariate normal density", {
  res <- run_manual_example(c(
    "matrix M = (1, -2)",
    "matrix V = (2, 0.5 \\ 0.5, 3)",
    "matrix X = (2.5, -0.5)",
    "display \"RESULT=\" + strofreal(lnmvnormalden(M, V, X), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_lnmvnormalden(c(1, -2), matrix(c(2, 0.5, 0.5, 3), 2, 2), c(2.5, -0.5)), tol = 1e-10)
})

