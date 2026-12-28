# Stata 19 Functions Reference Manual - binomialtail(n,k,p)
test_that("fn binomialtail: upper tail probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(binomialtail(10, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_binomial_tail(10, 3, 0.4))
})

