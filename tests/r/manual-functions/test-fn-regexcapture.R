# Stata 19 Functions Reference Manual - regexcapture(n)
test_that("fn regexcapture: subexpression from previous regex match", {
  res <- run_manual_example(c(
    "scalar m = regexm(\"abc123\", \"([0-9]+)\")",
    "display \"RESULT=[\" + regexcapture(1) + \"]\""  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "123")
})

