# Stata 19 Functions Reference Manual - regexreplaceall(s1,re,s2)
test_that("fn regexreplaceall: replace all regex matches", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + regexreplaceall(\"abc123abc456\", \"[0-9]+\", \"X\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "abcXabcX")
})

