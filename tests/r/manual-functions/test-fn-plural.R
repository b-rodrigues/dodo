# Stata 19 Functions Reference Manual - plural(n,s)
test_that("fn plural: plural of string", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + plural(2, \"horse\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, paste0("horse", "s"))
})

