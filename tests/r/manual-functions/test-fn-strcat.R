# Stata 19 Functions Reference Manual - strcat(s1,s2)
test_that("fn strcat: strcat does not exist in Stata", {
  res <- run_manual_example(c(
    "display strcat(\"a\", \"b\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_true(res$status != 0L, info = res$output)
  expect_match(res$output, "unknown function|133", ignore.case = TRUE)
})

