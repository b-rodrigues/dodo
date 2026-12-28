# Stata 19 Functions Reference Manual - strrtrim(s)
test_that("fn strrtrim: trim trailing blanks", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strrtrim(\"abc  \") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "abc")
})

