# Stata 19 Functions Reference Manual - sum(x)
test_that("fn sum: running sum treats missing as zero", {
  res <- run_manual_example(c(
    "clear",
    "input x",
    "1",
    ".",
    "3",
    "end",
    "generate y = sum(x)",
    "display \"Y1=\" + strofreal(y[1], \"%21.17g\")",
    "display \"Y2=\" + strofreal(y[2], \"%21.17g\")",
    "display \"RESULT=\" + strofreal(y[3], \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1, tag = "Y1")
  expect_fn_number(res, 1, tag = "Y2")
  expect_fn_number(res, 4)
})

