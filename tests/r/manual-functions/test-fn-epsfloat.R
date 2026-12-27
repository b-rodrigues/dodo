# Stata 19 Functions Reference Manual - epsfloat()
test_that("fn epsfloat: float machine precision", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(epsfloat(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2^-23)
})

