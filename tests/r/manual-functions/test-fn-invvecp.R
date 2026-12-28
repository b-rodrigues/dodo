# Stata 19 Functions Reference Manual - invvecp(M)
test_that("fn invvecp: symmetric matrix from upper triangle vector", {
  res <- run_manual_example(c(
    "matrix V = (1 \\ 2 \\ 3 \\ 4 \\ 5 \\ 6)",
    "matrix A = invvecp(V)",
    "display \"M11=\" + strofreal(A[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(A[1,2], \"%21.17g\")",
    "display \"M13=\" + strofreal(A[1,3], \"%21.17g\")",
    "display \"M21=\" + strofreal(A[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(A[2,2], \"%21.17g\")",
    "display \"M23=\" + strofreal(A[2,3], \"%21.17g\")",
    "display \"M31=\" + strofreal(A[3,1], \"%21.17g\")",
    "display \"M32=\" + strofreal(A[3,2], \"%21.17g\")",
    "display \"M33=\" + strofreal(A[3,3], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Per [FN] Matrix functions: invvecp() fills the upper triangle column-by-column.
  expected <- matrix(c(1, 2, 4, 2, 3, 5, 4, 5, 6), 3, 3)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

