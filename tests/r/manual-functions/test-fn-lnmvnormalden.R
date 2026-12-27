# Stata 19 Functions Reference Manual - lnmvnormalden(M,V,X)
test_that("fn lnmvnormalden: log multivariate normal density", {
  res <- run_manual_example(c(
    "matrix M = (0, 0)",
    "matrix V = (1, 0 \\ 0, 1)",
    "matrix X = (0, 0)",
    "display \"RESULT=\" + strofreal(lnmvnormalden(M, V, X), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_lnmvnormalden(c(0, 0), diag(2), c(0, 0)), tol = 1e-10)
})

