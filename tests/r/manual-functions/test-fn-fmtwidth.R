# Stata 19 Functions Reference Manual - fmtwidth(fmtstr)
test_that("fn fmtwidth: width of format string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(fmtwidth(\"%9.2f\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 9)
})

