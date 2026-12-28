# Stata 19 Functions Reference Manual - dmy(D,M,Y)
test_that("fn dmy: date from day month year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dmy(1, 1, 1960), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

