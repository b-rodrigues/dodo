# Stata 19 Functions Reference Manual - ustrregexs(n)
test_that("fn ustrregexs: subexpression from previous ustrregexm", {
  res <- run_manual_example(c(
    "scalar m = ustrregexm(\"abc123\", \"([0-9]+)\")",
    "display \"RESULT=[\" + ustrregexs(1) + \"]\""  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "123")
})

