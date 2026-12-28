# Stata 19 Functions Reference Manual - invexponentialtail(b,p)
test_that("fn invexponentialtail: inverse exponential upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invexponentialtail(2, 0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_invexponential(2, 0.25, tail = TRUE))
})

