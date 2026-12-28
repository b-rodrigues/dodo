# Stata 19 Functions Reference Manual - log1p(x)
test_that("fn log1p: alias for ln1p", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(log1p(1e-6), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log1p(1e-6))
})

