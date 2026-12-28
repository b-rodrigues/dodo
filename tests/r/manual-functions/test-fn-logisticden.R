# Stata 19 Functions Reference Manual - logisticden(x)
test_that("fn logisticden: logistic density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(logisticden(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dlogis(0.5))
})

