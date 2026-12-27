# Stata 19 Functions Reference Manual - hypergeometric(N,K,n,k)
test_that("fn hypergeometric: hypergeometric cumulative probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(hypergeometric(50, 10, 5, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_hypergeom(50, 10, 5, 2))
})

