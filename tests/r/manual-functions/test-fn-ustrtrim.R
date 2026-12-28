# Stata 19 Functions Reference Manual - ustrtrim(s)
test_that("fn ustrtrim: trim both ends Unicode whitespace", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrtrim(\" this \") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, trimws(" this "))
})

