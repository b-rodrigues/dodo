# Stata 19 Functions Reference Manual - rigaussian(m,a)
test_that("fn rigaussian: inverse Gaussian variate positive", {
  res <- run_manual_example(c(
    "set seed 12345",
    "scalar u = rigaussian(2, 3)",
    "display \"RESULT=\" + strofreal(cond(u > 0 & u < 8e307, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

