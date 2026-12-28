# Stata 19 Functions Reference Manual - ustrfrom(s,enc,mode)
test_that("fn ustrfrom: convert encoding to UTF-8", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrfrom(\"caf\" + char(233), \"latin1\", 1) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, paste0("caf", intToUtf8(233)))
})

