# Stata 19 Functions Reference Manual - lngamma(x)
test_that("fn lngamma: log gamma", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lngamma(2.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, lgamma(2.5))
})

