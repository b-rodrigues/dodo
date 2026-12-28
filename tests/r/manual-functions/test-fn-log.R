# Stata 19 Functions Reference Manual - log(x)
test_that("fn log: alias for ln", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(log(2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, log(2))
})

