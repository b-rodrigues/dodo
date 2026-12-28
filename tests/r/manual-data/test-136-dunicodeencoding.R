# Stata 19 Data Management Reference Manual — unicode encoding
# https://www.stata.com/manuals/dunicodeencoding.pdf
#
# Remarks examples:
#   unicode encoding list Windows-1252
#   unicode encoding list *windows*
#   unicode encoding alias ibm-913_P100-2000

test_that("dunicodeencoding: manual example lists encodings and aliases", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(c(
    "unicode encoding list Windows-1252",
    "unicode encoding list *windows*",
    "unicode encoding alias ibm-913_P100-2000",
    "unicode encoding list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "[Ww]indows-1252")
  expect_manual_output_match(res, "windows")
  expect_manual_output_match(res, "ibm-913")
  expect_manual_output_match(res, "UTF-8|utf-8|UTF8")
})
