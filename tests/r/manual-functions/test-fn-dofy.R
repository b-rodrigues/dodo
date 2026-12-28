# Stata 19 Functions Reference Manual - dofy(ey)
test_that("fn dofy: date from year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofy(1960), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

