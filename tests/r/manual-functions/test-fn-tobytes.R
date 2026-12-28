# Stata 19 Functions Reference Manual - tobytes(s,n)
test_that("fn tobytes: escaped decimal bytes", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + tobytes(\"abc\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stata_tobytes("abc"))
})

