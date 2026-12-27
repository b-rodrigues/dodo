# Stata 19 Functions Reference Manual - yw(Y,W)
test_that("fn yw: weekly date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(yw(2020, 1), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_yw(2020, 1))
})
