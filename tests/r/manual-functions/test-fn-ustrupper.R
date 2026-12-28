# Stata 19 Functions Reference Manual - ustrupper(s,loc)
test_that("fn ustrupper: Unicode uppercase", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrupper(\"médiane\", \"fr\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_trans_toupper("médiane", locale = "fr"))
})

