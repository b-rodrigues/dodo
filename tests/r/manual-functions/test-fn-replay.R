# Stata 19 Functions Reference Manual - replay()
test_that("fn replay: detects empty 0 macro", {
  res <- run_manual_example(c(
    "program define testreplay",
    "  display \"RESULT=\" + strofreal(replay(), \"%21.17g\")",
    "end",
    "testreplay"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

