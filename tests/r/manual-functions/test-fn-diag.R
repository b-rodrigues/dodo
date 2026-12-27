# Stata 19 Functions Reference Manual - diag(M)
test_that("fn diag: diagonal matrix from column vector", {
  res <- run_manual_example(c(
    "matrix V = (1 \\ 2)",
    "matrix D = diag(V)",
    "display \"M11=\" + strofreal(D[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(D[1,2], \"%21.17g\")",
    "display \"M21=\" + strofreal(D[2,1], \"%21.17g\")",
    "display \"M22=\" + strofreal(D[2,2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- diag(c(1, 2))
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

