# Stata 19 Functions Reference Manual - ustrltrim(s)
test_that("fn ustrltrim: trim leading Unicode whitespace", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrltrim(\" this\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, trimws(" this", which = "left"))
})

