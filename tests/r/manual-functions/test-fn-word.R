# Stata 19 Functions Reference Manual - word(s,n)
test_that("fn word: nth word in a string", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + word(\"hello brave new world\", 3) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stata_word("hello brave new world", 3))
})
