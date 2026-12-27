# Stata 19 Functions Reference Manual - ustrunescape(s)
test_that("fn ustrunescape: unescape Unicode escape sequence", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrunescape(char(92) + \"u0061\" + char(92) + \"u0062\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "ab")
})

