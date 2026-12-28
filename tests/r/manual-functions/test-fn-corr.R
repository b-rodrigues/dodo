# Stata 19 Functions Reference Manual - corr(M)
test_that("fn corr: correlation matrix", {
  res <- run_manual_example(c(
    "matrix A = (4, 1 \\ 1, 9)",
    "matrix C = corr(A)",
    "display \"C11=\" + strofreal(C[1,1], \"%21.17g\")",
    "display \"C12=\" + strofreal(C[1,2], \"%21.17g\")",
    "display \"C21=\" + strofreal(C[2,1], \"%21.17g\")",
    "display \"C22=\" + strofreal(C[2,2], \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_matrix(res, cov2cor(matrix(c(4, 1, 1, 9), 2, 2)), prefix = "C")
})

