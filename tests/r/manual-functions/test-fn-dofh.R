# Stata 19 Functions Reference Manual - dofh(eh)
test_that("fn dofh: date from half-year", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(dofh(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

