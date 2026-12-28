# Stata 19 Functions Reference Manual - rownumb(M,s)
test_that("fn rownumb: row number by name", {
  res <- run_manual_example(c(
    "matrix A = (1, 2 \\ 3, 4)",
    "matrix rownames A = r1 r2",
    "display \"RESULT=\" + strofreal(rownumb(A, \"r2\"), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

