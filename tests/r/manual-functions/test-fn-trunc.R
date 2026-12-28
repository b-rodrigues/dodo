# Stata 19 Functions Reference Manual - trunc(x)
test_that("fn trunc: truncate toward zero", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(trunc(-2.7), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -2)
})

