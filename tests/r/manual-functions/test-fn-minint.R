# Stata 19 Functions Reference Manual - minint()
test_that("fn minint: smallest int", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(minint(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, -32767)
})

