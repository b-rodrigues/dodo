# Stata 19 Functions Reference Manual - rownfreeparms(M)
test_that("fn rownfreeparms: number of free parameter rows", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate x = 1",
    "generate z = 1",
    "matrix A = (1 \\ 2 \\ 3)",
    "matrix rownames A = 1b.x 2.x o.z",
    "display \"RESULT=\" + strofreal(rownfreeparms(A), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

