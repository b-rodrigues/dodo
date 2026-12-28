# Stata 19 Functions Reference Manual - mmC(etC)
test_that("fn mmC: minute from etC datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(mmC(tC(31dec2016 23:59:60)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 59)
})

