# Stata 19 Functions Reference Manual - recode(x,x1,...,xn)
test_that("fn recode: recode value", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(recode(2.5, 1, 2, 3), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 3)
})

