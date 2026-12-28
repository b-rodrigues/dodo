# Stata 19 Functions Reference Manual - lnigammaden(a,b,x)
test_that("fn lnigammaden: log inverse gamma density", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(lnigammaden(2, 3, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2 * log(3) - lgamma(2) - 3 * log(1.5) - 3/1.5)
})

