# Stata 19 Functions Reference Manual - cholesky(A)
test_that("fn cholesky: upper Cholesky factor", {
  res <- run_manual_example(c(
    "matrix A = (4, 2 \\ 2, 3)",
    "matrix L = cholesky(A)",
    "display \"M11=\" + strofreal(L[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(L[1,2], \"%21.17g\")",
    "display \"M21=\" + strofreal(L[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(L[2,2], \"%21.17g\")",
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_matrix(res, t(chol(matrix(c(4, 2, 2, 3), 2, 2))))
})

