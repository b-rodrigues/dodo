# Stata 19 Functions Reference Manual - tin(d1,d2)
test_that("fn tin: inclusive time interval", {
  res <- run_manual_example(c(
    "clear",
    "set obs 3",
    "generate t = _n",
    "tsset t",
    "generate inrange_t = tin(1, 2)",
    "display \"RESULT=\" + strofreal(inrange_t[2], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

