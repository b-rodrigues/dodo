# Stata 19 Functions Reference Manual - laplace(m,b,x)
test_that("fn laplace: Laplace CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(laplace(1, 2, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_laplace_cdf(1, 2, 1.5))
})

