# Stata 19 Functions Reference Manual - stritrim(s)
test_that("fn stritrim: collapse internal blanks", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + stritrim(\"a   b\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, gsub(" +", " ", "a   b"))
})

