# Stata 19 Functions Reference Manual - ssC(etC)
test_that("fn ssC: second from etC datetime", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ssC(tC(31dec2016 23:59:60)), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 60)
})

