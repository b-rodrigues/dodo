# Stata 19 Functions Reference Manual - poissonp(m,k)
test_that("fn poissonp: Poisson probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(poissonp(3, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dpois(2, 3))
})

