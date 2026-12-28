# Stata 19 Functions Reference Manual - matuniform(r,c)
test_that("fn matuniform: random matrix dimensions and range", {
  res <- run_manual_example(c(
    "matrix U = matuniform(2, 3)",
    "display \"RESULT=\" + strofreal(cond(rowsof(U) == 2 & colsof(U) == 3 & U[1,1] > 0 & U[1,1] < 1, 1, 0), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

