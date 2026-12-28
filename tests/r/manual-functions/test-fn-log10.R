# Stata 19 Functions Reference Manual - log10(x)
test_that("fn log10: base-10 logarithm", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(log10(100), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log10(100))
})

