# Stata 19 Functions Reference Manual - strltrim(s)
test_that("fn strltrim: trim leading blanks", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strltrim(\"  abc\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "abc")
})

