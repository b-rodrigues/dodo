# Stata 19 Functions Reference Manual - ustrtoname(s,p)
test_that("fn ustrtoname: translate Unicode string to Stata name", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrtoname(\"the médiane\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, gsub(" ", "_", "the médiane", fixed = TRUE))
})

