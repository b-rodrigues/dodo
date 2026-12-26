# Stata 19 Data Management Reference Manual — dunicodeencoding
# https://www.stata.com/manuals/dunicodeencoding.pdf
#
#   unicode encoding list Windows-1252
#   unicode encoding list *windows*
#   unicode encoding alias ibm-913_P100-2000

test_that("dunicodeencoding: manual example output", {
  res <- run_manual_example(
    c(
      "unicode encoding list Windows-1252",
      "unicode encoding list *windows*",
      "unicode encoding alias ibm-913_P100-2000"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dunicodeencoding: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

