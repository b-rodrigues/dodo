# Stata 19 Functions Reference Manual - missing(x1,x2,...,xn)
test_that("fn missing: missing test", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(missing(.), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

