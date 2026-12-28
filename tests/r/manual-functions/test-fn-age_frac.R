# Stata 19 Functions Reference Manual - age_frac(edDOB,ed[,snl])
test_that("fn age_frac: age including fractional part", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(age_frac(mdy(1, 1, 2000), mdy(7, 2, 2021)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 21 + 182 / 365, tol = 1e-6)
})

