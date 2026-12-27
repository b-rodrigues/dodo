# Stata 19 Functions Reference Manual - ustrword(s,n,loc)
test_that("fn ustrword: nth Unicode word", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrword(\"Parlez-vous français\", 1, \"fr\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "Parlez")
})

