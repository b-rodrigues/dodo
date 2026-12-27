# Stata 19 Functions Reference Manual - ustrfix(s,rep)
test_that("fn ustrfix: fix invalid UTF-8", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrfix(char(200)) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, intToUtf8(0xfffd))
})

