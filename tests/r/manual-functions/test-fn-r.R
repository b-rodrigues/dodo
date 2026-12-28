# Stata 19 Functions Reference Manual - r(name)
test_that("fn r: stored r(N) after summarize", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "summarize price",
    "display \"RESULT=\" + strofreal(r(N), \"%21.17g\")"
  ), data = "auto")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 74)
})

