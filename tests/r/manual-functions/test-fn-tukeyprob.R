# Stata 19 Functions Reference Manual - tukeyprob(k,df,x)
test_that("fn tukeyprob: Tukey Studentized range probability", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(tukeyprob(2, 10, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_tukeyprob(2, 10, 1.5))
})

