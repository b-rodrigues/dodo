# Stata 19 Functions Reference Manual - regexcapturenamed(grp)
test_that("fn regexcapturenamed: named subexpression from previous match", {
  res <- run_manual_example(c(
    "scalar m = regexmatch(\"abc123\", \"(?<num>[0-9]+)\")",
    "display \"RESULT=[\" + regexcapturenamed(\"num\") + \"]\""  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "123")
})

