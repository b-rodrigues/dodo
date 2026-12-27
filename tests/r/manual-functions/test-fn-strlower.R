# Stata 19 Functions Reference Manual - strlower(s)
test_that("fn strlower: lowercase ASCII", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strlower(\"THIS\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "this")
})

