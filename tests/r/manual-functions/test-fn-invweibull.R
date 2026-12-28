# Stata 19 Functions Reference Manual - invweibull(a,b,p)
test_that("fn invweibull: inverse Weibull CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invweibull(2, 3, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invweibull(2, 3, 0.25))
})

