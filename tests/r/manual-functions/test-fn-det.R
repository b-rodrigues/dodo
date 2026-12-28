# Stata 19 Functions Reference Manual - det(M)
test_that("fn det: determinant", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "display \"RESULT=\" + strofreal(det(A), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, det(matrix(c(1, 3, 2, 4), 2, 2)))
})

