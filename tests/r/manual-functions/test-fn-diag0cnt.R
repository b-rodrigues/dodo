# Stata 19 Functions Reference Manual - diag0cnt(M)
test_that("fn diag0cnt: count zeros on diagonal", {
  res <- run_manual_example(c(
    "matrix A = (0, 1 \\ 1, 0)",
    "display \"RESULT=\" + strofreal(diag0cnt(A), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

