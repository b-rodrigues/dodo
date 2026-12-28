# Stata 19 Functions Reference Manual - irecode(x,x1,...,xn)
test_that("fn irecode: recoding interval index", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(irecode(2.5, 1, 2, 3), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

