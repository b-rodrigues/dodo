# Stata 19 Functions Reference Manual - invvech(M)
test_that("fn invvech: symmetric matrix from lower triangle vector", {
  res <- run_manual_example(c(
    "matrix V = (1 \\ 2 \\ 3)",
    "matrix A = invvech(V)",
    "display \"M11=\" + strofreal(A[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(A[1,2], \"%21.17g\")",
    "display \"M21=\" + strofreal(A[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(A[2,2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- matrix(c(1, 2, 2, 3), 2, 2)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

