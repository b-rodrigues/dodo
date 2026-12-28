# Stata 19 Functions Reference Manual - caller()
test_that("fn caller: calling Stata version is in range", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cond(caller() >= 1 & caller() <= 19, 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})
