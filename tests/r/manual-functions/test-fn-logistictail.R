# Stata 19 Functions Reference Manual - logistictail(x)
test_that("fn logistictail: logistic upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(logistictail(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, plogis(0.5, lower.tail = FALSE))
})

