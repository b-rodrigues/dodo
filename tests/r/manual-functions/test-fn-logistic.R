# Stata 19 Functions Reference Manual - logistic(x)
test_that("fn logistic: logistic CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(logistic(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, plogis(0.5))
})

