# Stata 19 Functions Reference Manual - subinword(s1,s2,s3,n)
test_that("fn subinword: replace first n word occurrences", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + subinword(\"this is the day\", \"is\", \"X\", 1) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "this X the day")
})

