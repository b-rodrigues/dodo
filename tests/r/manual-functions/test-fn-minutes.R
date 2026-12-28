# Stata 19 Functions Reference Manual - minutes(ms)
test_that("fn minutes: milliseconds to minutes", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(minutes(60000), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

