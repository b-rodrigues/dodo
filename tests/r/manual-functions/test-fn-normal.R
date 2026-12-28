# Stata 19 Functions Reference Manual - normal(z)
test_that("fn normal: standard normal CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(normal(0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pnorm(0.5))
})

