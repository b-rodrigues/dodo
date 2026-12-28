# Stata 19 Functions Reference Manual - hadamard(M,N)
test_that("fn hadamard: Hadamard elementwise product", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "matrix B = (5, 6 \\ 7, 8)",
    "matrix H = hadamard(A, B)",
    "display \"M11=\" + strofreal(H[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(H[1,2], \"%21.17g\")",
    "display \"M21=\" + strofreal(H[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(H[2,2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- matrix(c(1, 3, 2, 4), 2, 2) * matrix(c(5, 7, 6, 8), 2, 2)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

