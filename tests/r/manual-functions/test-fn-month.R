# Stata 19 Functions Reference Manual - month(ed)
test_that("fn month: month of date", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(month(0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

