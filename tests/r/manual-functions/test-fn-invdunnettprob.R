# Stata 19 Functions Reference Manual - invdunnettprob(k,df,p)
test_that("fn invdunnettprob: inverse Dunnett multiple range probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invdunnettprob(2, 10, 0.9), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invdunnettprob(2, 10, 0.9), tol = 1e-6)
})

