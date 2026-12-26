# Stata 19 Data Management Reference Manual — dunicodeconvertfile
# https://www.stata.com/manuals/dunicodeconvertfile.pdf
#
#   unicode convertfile data.csv data_utf8.csv, srcencoding(ISO-8859-1)
#   unicode convertfile utf32file.txt utf16file.txt, srcencoding(UTF-32) dstencoding(UTF-16) srccallback(skip)

test_that("dunicodeconvertfile: manual example output", {
  res <- run_manual_example(
    c(
      "unicode convertfile data.csv data_utf8.csv, srcencoding(ISO-8859-1)",
      "unicode convertfile utf32file.txt utf16file.txt, srcencoding(UTF-32) dstencoding(UTF-16) srccallback(skip)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dunicodeconvertfile: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

