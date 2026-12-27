# Stata 19 Functions Reference Manual - epsdouble()
test_that("fn epsdouble: double machine precision", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(epsdouble(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, .Machine$double.eps)
})

