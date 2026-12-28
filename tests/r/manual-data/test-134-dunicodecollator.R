# Stata 19 Data Management Reference Manual — unicode collator
# https://www.stata.com/manuals/dunicodecollator.pdf
#
# Syntax:
#   unicode collator list [ pattern ]
#
# Remarks: Stata supports hundreds of locales, but only about 100 have a
# language-specific collator. For Zulu, zu is a general locale and zu ZA is
# Zulu specific to South Africa; only zu has a language-specific collator.

test_that("dunicodecollator: manual syntax lists locales with a collator", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(c(
    "unicode collator list all",
    "unicode collator list en",
    "unicode collator list zu"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\ben\\b")
  expect_manual_output_match(res, "\\bzu\\b")
})

test_that("dunicodecollator: manual pattern forms are accepted", {
  skip("ICU Unicode suite not yet implemented")
  res <- run_manual_example(c(
    "unicode collator list *en*",
    "unicode collator list en*",
    "unicode collator list *zu"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\ben\\b")
  expect_manual_output_match(res, "\\bzu\\b")
})
