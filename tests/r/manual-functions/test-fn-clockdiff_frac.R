# Stata 19 Functions Reference Manual - clockdiff_frac(etc1,etc2,su)
test_that("fn clockdiff_frac: etc datetime fractional difference", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(clockdiff_frac(0, 5400000, \"hour\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1.5)
})

