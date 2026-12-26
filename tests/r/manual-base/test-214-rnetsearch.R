# Stata 19 Base Reference Manual — net search
# https://www.stata.com/manuals/rnetsearch.pdf
#
# Manual examples:
#   net search random effect
#   net search weesie
#   net search weesie, nosj
#   net search kursus, file

test_that("netsearch: manual example commands", {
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
  expect_manual_output_match(res, "Search of web resources|packages? found|Stata Journal")
})
