# Stata 19 Functions Reference Manual - hypergeometricp(N,K,n,k)
test_that("fn hypergeometricp: hypergeometric probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(hypergeometricp(50, 10, 5, 2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, dhyper(2, 10, 40, 5))
})

