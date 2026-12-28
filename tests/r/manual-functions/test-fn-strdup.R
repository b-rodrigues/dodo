# Stata 19 Functions Reference Manual - strdup(s1,n)
test_that("fn strdup: strdup does not exist in Stata", {
  res <- run_manual_example(c(
    "display strdup(\"a\", 3)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_true(res$status != 0L, info = res$output)
  expect_match(res$output, "unknown function|133", ignore.case = TRUE)
})

