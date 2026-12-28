# Stata 19 Functions Reference Manual - ym(Y,M)
test_that("fn ym: monthly date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ym(2020, 7), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_ym(2020, 7))
})
