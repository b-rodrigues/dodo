# Stata 19 Functions Reference Manual - invtukeyprob(k,df,p)
test_that("fn invtukeyprob: inverse Tukey probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invtukeyprob(2, 10, 0.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, sqrt(2) * qt(0.75, 10), tol = 1e-8)
})

