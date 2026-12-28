# Stata 19 Functions Reference Manual - rt(df)
test_that("fn rt: Student t variate finite", {
  res <- run_manual_example(c(
    "set seed 12345",
    "scalar u = rt(5)",
    "display \"RESULT=\" + strofreal(cond(u > -8e307 & u < 8e307, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

