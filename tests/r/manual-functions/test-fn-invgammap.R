# Stata 19 Functions Reference Manual - invgammap(a,p)
test_that("fn invgammap: inverse gamma CDF", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invgammap(2, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qgamma(0.25, shape = 2))
})

