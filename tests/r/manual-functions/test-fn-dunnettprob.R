# Stata 19 Functions Reference Manual - dunnettprob(k,df,x)
test_that("fn dunnettprob: Dunnett multiple range probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dunnettprob(2, 10, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_dunnettprob(2, 10, 1.5), tol = 1e-6)
})

