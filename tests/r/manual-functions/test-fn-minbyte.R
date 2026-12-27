# Stata 19 Functions Reference Manual - minbyte()
test_that("fn minbyte: smallest byte", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(minbyte(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -127)
})

