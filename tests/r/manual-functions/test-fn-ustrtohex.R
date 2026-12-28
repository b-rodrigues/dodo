# Stata 19 Functions Reference Manual - ustrtohex(s,n)
test_that("fn ustrtohex: escaped Unicode code points", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrtohex(\"abc\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stata_ustrtohex("abc"))
})

