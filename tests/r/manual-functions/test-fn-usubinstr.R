# Stata 19 Functions Reference Manual - usubinstr(s1,s2,s3,n)
test_that("fn usubinstr: replace first n Unicode substrings", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + usubinstr(\"de très près\", \"ès\", \"es\", 1) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, sub("ès", "es", "de très près", fixed = TRUE))
})

