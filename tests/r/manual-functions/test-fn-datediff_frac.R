# Stata 19 Functions Reference Manual - datediff_frac(ed1,ed2,su[,snl])
test_that("fn datediff_frac: fractional date difference", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(datediff_frac(mdy(1, 1, 2021), mdy(2, 15, 2021), \"month\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1.5, tol = 1e-6)
})

