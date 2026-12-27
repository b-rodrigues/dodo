# Stata 19 Functions Reference Manual - soundex(s)
test_that("fn soundex: soundex code", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + soundex(\"Ashcraft\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "A226")
})

