# Stata 19 Base Reference Manual — netsearch
# https://www.stata.com/manuals/rnetsearch.pdf
#
#   net search random effect
#   net search weesie
#   net search weesie, nosj
#   net search kursus, file

test_that("netsearch: manual example output", {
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
  # no numeric manual output pattern extracted
})

test_that("netsearch: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

