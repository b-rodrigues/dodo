# Stata 19 Functions Reference Manual - I(n)
test_that("fn I: identity matrix", {
  res <- run_manual_example(c(
    "matrix A = I(2)",
    "display \"RESULT=\" + strofreal(A[2,2], \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

