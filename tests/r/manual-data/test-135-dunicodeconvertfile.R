# Stata 19 Data Management Reference Manual — unicode convertfile
# https://www.stata.com/manuals/dunicodeconvertfile.pdf
#
# Examples:
#   unicode convertfile data.csv data_utf8.csv, srcencoding(ISO-8859-1)
#   unicode convertfile utf32file.txt utf16file.txt, srcencoding(UTF-32)
#       dstencoding(UTF-16) srccallback(skip)

test_that("dunicodeconvertfile: manual example converts Latin-1 to UTF-8", {
  skip("ICU Unicode suite not yet implemented")
  latin1 <- as.raw(c(0x6e, 0x61, 0x6d, 0x65, 0x0a, 0x63, 0x61, 0x66, 0xe9, 0x0a))
  res <- run_manual_example(
    c(
      "unicode convertfile data.csv data_utf8.csv, srcencoding(ISO-8859-1)",
      "shell test -s data_utf8.csv && echo CONVERTED",
      "type data_utf8.csv"
    ),
    files_raw = list("data.csv" = latin1)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "CONVERTED")
  expect_manual_output_match(res, "name")
  expect_manual_output_match(res, paste0("caf", intToUtf8(0xe9)))
})

test_that("dunicodeconvertfile: manual example converts UTF-32 to UTF-16", {
  skip("ICU Unicode suite not yet implemented")
  utf32 <- as.raw(c(
    0x00, 0x00, 0x00, 0x68,
    0x00, 0x00, 0x00, 0x69,
    0x00, 0x00, 0x00, 0x0a
  ))
  res <- run_manual_example(
    c(
      "unicode convertfile utf32file.txt utf16file.txt, srcencoding(UTF-32) dstencoding(UTF-16) srccallback(skip)",
      "shell test -s utf16file.txt && echo CONVERTED"
    ),
    files_raw = list("utf32file.txt" = utf32)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "CONVERTED")
})
