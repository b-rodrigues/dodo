# Stata 19 Functions Reference Manual - invgammaptail(a,p)
test_that("fn invgammaptail: inverse gamma upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invgammaptail(2, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qgamma(0.25, shape = 2, lower.tail = FALSE))
})

