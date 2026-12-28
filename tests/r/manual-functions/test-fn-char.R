# Stata 19 Functions Reference Manual - char(n)
test_that("fn char: character from code", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + char(65) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "A")
})

