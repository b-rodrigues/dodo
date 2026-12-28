# Stata 19 Functions Reference Manual - regexr(s1,re,s2)
test_that("fn regexr: replace first regex match", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + regexr(\"abc123abc\", \"[0-9]+\", \"X\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "abcXabc")
})

