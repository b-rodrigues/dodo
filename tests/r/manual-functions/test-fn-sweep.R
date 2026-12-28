# Stata 19 Functions Reference Manual - sweep(M,i)
test_that("fn sweep: sweep around first pivot", {
  res <- run_manual_example(c(
    "matrix A = (2, 1 \\ 1, 3)",
    "matrix B = sweep(A, 1)",
    "display \"M11=\" + strofreal(B[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(B[1,2], \"%21.17g\")",
    "display \"M21=\" + strofreal(B[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(B[2,2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- matrix(c(0.5, -0.5, 0.5, 2.5), 2, 2)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

