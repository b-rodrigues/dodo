# Stata 19 Functions Reference Manual - int(x)
test_that("fn int: truncate toward zero", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(int(-2.7), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -2)
})

