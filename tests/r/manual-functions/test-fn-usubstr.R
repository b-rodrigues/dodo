# Stata 19 Functions Reference Manual - usubstr(s,n1,n2)
test_that("fn usubstr: Unicode substring", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + usubstr(\"médiane\", 2, 3) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_sub("médiane", 2, 4))
})

