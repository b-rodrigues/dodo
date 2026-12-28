# Stata 19 Functions Reference Manual - get(systemname)
test_that("fn get: copy system matrix", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "regress price mpg",
    "matrix B = get(_b)",
    "display \"RESULT=\" + strofreal(colsof(B), \"%21.17g\")"  ), data = "auto")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2)
})

