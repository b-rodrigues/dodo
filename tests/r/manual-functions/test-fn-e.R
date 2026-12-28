# Stata 19 Functions Reference Manual - e(name)
test_that("fn e: stored e(N) after regression", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "regress price mpg",
    "display \"RESULT=\" + strofreal(e(N), \"%21.17g\")"  ), data = "auto")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 74)
})

