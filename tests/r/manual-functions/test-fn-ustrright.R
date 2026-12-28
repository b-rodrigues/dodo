# Stata 19 Functions Reference Manual - ustrright(s,n)
test_that("fn ustrright: last n Unicode characters", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrright(\"médiane\", 3) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_sub("médiane", -3, -1))
})

