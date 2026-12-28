# Stata 19 Functions Reference Manual - ibeta(a,b,x)
test_that("fn ibeta: beta CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ibeta(2, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pbeta(0.4, 2, 3))
})

