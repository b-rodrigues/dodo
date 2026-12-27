# Stata 19 Functions Reference Manual - rnbinomial(n,p)
test_that("fn rnbinomial: negative binomial variate nonnegative integer", {
  res <- run_manual_example(c(
    "set seed 12345",
    "display \"RESULT=\" + strofreal(cond(rnbinomial(5, 0.4) >= 0 & floor(rnbinomial(5, 0.4)) == rnbinomial(5, 0.4), 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

