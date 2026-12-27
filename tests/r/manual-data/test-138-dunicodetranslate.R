# Stata 19 Data Management Reference Manual — unicode translate
# https://www.stata.com/manuals/dunicodetranslate.pdf
#
# Overview of the process:
#   unicode analyze myfile.dta
#   unicode encoding set encoding
#   unicode translate myfile.dta
#
# and for all files:
#   unicode analyze *
#   unicode encoding set encoding
#   unicode translate *

latin1_do <- as.raw(c(
  0x6c, 0x61, 0x62, 0x65, 0x6c, 0x20, 0x22,  # label "
  0x63, 0x61, 0x66, 0xe9, 0x22, 0x0a        # caf\xe9"\n
))

test_that("dunicodetranslate: manual single-file workflow translates a do-file", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(
    c(
      "unicode analyze myfile.do",
      "unicode encoding set ISO-8859-1",
      "unicode translate myfile.do",
      "type myfile.do",
      "shell test -d bak.stunicode && echo BACKUP"
    ),
    files_raw = list("myfile.do" = latin1_do)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "File myfile\\.do \\(text ?file\\)")
  expect_manual_output_match(res, "File (successfully )?translated|translated")
  expect_manual_output_match(res, paste0("caf", intToUtf8(0xe9)))
  expect_manual_output_match(res, "BACKUP")
})

test_that("dunicodetranslate: manual wildcard workflow translates all Stata files", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(
    c(
      "unicode analyze *",
      "unicode encoding set ISO-8859-1",
      "unicode translate *",
      "type myfile.do"
    ),
    files_raw = list("myfile.do" = latin1_do)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file\\(s\\) specified|file\\(s\\) to be examined")
  expect_manual_output_match(res, paste0("caf", intToUtf8(0xe9)))
})

test_that("dunicodetranslate: manual restore and erasebackups require badidea", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(
    c(
      "unicode encoding set ISO-8859-1",
      "unicode translate myfile.do",
      "unicode restore myfile.do",
      "unicode erasebackups"
    ),
    files_raw = list("myfile.do" = latin1_do)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "badidea")
})
