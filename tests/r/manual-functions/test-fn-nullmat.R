# Stata 19 Functions Reference Manual - nullmat(matname)
test_that("fn nullmat: generalized null matrix join", {
  res <- run_manual_example(c(
    "matrix v = (nullmat(v), 1)",
    "matrix v = (nullmat(v), 2)",
    "display \"M11=\" + strofreal(v[1,1], \"%21.17g\")",
    "display \"M12=\" + strofreal(v[1,2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- matrix(c(1, 2), nrow = 1)
  for (i in seq_len(nrow(expected))) for (j in seq_len(ncol(expected))) {
    expect_fn_number(res, expected[i, j], tag = sprintf("M%d%d", i, j))
  }
})

