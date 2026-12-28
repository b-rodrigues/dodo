# Stata 19 Functions Reference Manual - rhypergeometric(N,K,n)
test_that("fn rhypergeometric: hypergeometric variate in range", {
  res <- run_manual_example(c(
    "set seed 12345",
    "scalar u = rhypergeometric(50, 10, 5)",
    "display \"RESULT=\" + strofreal(cond(u >= 0 & u <= 5 & floor(u) == u, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

