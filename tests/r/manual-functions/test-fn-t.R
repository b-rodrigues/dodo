# Stata 19 Functions Reference Manual - t(df,t)
test_that("fn t: Student t CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(t(5, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pt(1.5, 5))
})

