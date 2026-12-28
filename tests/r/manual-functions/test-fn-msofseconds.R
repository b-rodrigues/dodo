# Stata 19 Functions Reference Manual - msofseconds(s)
test_that("fn msofseconds: seconds to milliseconds", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(msofseconds(2), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 2000)
})

