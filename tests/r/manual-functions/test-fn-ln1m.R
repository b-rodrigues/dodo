# Stata 19 Functions Reference Manual - ln1m(x)
test_that("fn ln1m: log of 1-x", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ln1m(0.1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log1p(-0.1))
})

