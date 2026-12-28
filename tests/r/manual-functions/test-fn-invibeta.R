# Stata 19 Functions Reference Manual - invibeta(a,b,p)
test_that("fn invibeta: inverse beta CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invibeta(2, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qbeta(0.4, 2, 3))
})

