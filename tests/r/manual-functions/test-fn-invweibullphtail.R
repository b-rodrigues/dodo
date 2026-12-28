# Stata 19 Functions Reference Manual - invweibullphtail(a,b,p)
test_that("fn invweibullphtail: inverse Weibull PH upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invweibullphtail(2, 3, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invweibull_ph(2, 3, 0.25, tail = TRUE))
})

