# Stata 19 Base Reference Manual — net search
# https://www.stata.com/manuals/rnetsearch.pdf
#
# Manual examples (rnetsearch.pdf prints no static output because results come
# from the live stata.com web index):
#   net search random effect
#   net search weesie
#   net search weesie, nosj
#   net search kursus, file

test_that("netsearch: manual example commands", {
  # Requires live network access to the stata.com web package index.
  skip("requires live network access to stata.com (net search not run offline)")
  res <- run_manual_example(
    c(
      "net search random effect",
      "net search weesie",
      "net search weesie, nosj",
      "net search kursus, file"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(contacting https://www\\.stata\\.com\\)")
  expect_manual_output_match(res, "([0-9]+ packages? found|no matches found)")
})
