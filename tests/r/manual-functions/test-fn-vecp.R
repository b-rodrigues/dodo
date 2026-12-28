# Stata 19 Functions Reference Manual - vecp(M)
test_that("fn vecp: upper triangle as column vector", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "matrix V = vecp(A)",
    "display \"M11=\" + strofreal(V[1,1], \"%21.17g\")",
    "display \"M21=\" + strofreal(V[2,1], \"%21.17g\")",
    "display \"M31=\" + strofreal(V[3,1], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- matrix(c(1, 2, 4), ncol = 1)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

