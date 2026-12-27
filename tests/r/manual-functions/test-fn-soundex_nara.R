# Stata 19 Functions Reference Manual - soundex_nara(s)
test_that("fn soundex_nara: NARA soundex code", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + soundex_nara(\"Ashcraft\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "A261")
})

