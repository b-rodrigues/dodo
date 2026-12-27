# Stata 19 Functions Reference Manual - rownfreeparms(M)
test_that("fn rownfreeparms: number of free parameter rows", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "display \"RESULT=\" + strofreal(rownfreeparms(A), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

