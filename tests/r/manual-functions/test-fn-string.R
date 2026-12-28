# Stata 19 Functions Reference Manual - string(n)
test_that("fn string: string synonym for strofreal", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + string(42) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "42")
})

