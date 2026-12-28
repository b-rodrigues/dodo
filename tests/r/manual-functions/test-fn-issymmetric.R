# Stata 19 Functions Reference Manual - issymmetric(M)
test_that("fn issymmetric: symmetry test", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 2, 3)",
    "display \"RESULT=\" + strofreal(issymmetric(A), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

