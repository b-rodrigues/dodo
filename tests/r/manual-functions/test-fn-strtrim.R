# Stata 19 Functions Reference Manual - strtrim(s)
test_that("fn strtrim: trim both ends", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strtrim(\"  abc  \") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "abc")
})

