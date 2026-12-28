# Stata 19 Functions Reference Manual - mreldif(X,Y)
test_that("fn mreldif: relative difference", {
  res <- run_manual_example(c(
    "matrix X = (5, 2)",
    "matrix Y = (3, 2)",
    "display \"RESULT=\" + strofreal(mreldif(X, Y), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_mreldif(matrix(c(5, 2), 1, 2), matrix(c(3, 2), 1, 2)))
})

