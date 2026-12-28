# Stata 19 Functions Reference Manual - rbinomial(n,p)
test_that("fn rbinomial: binomial variate in range", {
  res <- run_manual_example(c(
    "set seed 12345",
    "scalar u = rbinomial(10, 0.5)",
    "display \"RESULT=\" + strofreal(cond(u >= 0 & u <= 10 & floor(u) == u, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

