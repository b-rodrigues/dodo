# Stata 19 Functions Reference Manual - maxint()
test_that("fn maxint: largest int", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(maxint(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 32740)
})

