# Stata 19 Functions Reference Manual - regexs(n)
test_that("fn regexs: subexpression from previous regexm", {
  res <- run_manual_example(c(
    "scalar m = regexm(\"abc123\", \"([0-9]+)\")",
    "display \"RESULT=[\" + regexs(1) + \"]\""  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "123")
})

