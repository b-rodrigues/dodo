# Stata 19 Functions Reference Manual - trigamma(x)
test_that("fn trigamma: trigamma function", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(trigamma(2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, trigamma(2.5))
})

