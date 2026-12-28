# Stata 19 Functions Reference Manual - ustrreverse(s)
test_that("fn ustrreverse: reverse Unicode string", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrreverse(\"médiane\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_reverse("médiane"))
})

