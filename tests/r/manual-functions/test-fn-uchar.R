# Stata 19 Functions Reference Manual - uchar(n)
test_that("fn uchar: Unicode character from code point", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + uchar(8364) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, intToUtf8(8364))
})

