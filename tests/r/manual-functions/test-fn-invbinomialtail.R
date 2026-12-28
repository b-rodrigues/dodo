# Stata 19 Functions Reference Manual - invbinomialtail(n,k,p)
test_that("fn invbinomialtail: inverse upper binomial", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invbinomialtail(10, 3, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, uniroot(function(q) pbinom(2, 10, q, lower.tail = FALSE) - 0.25, c(1e-9, 1 - 1e-9), tol = 1e-12)$root, tol = 1e-7)
})

