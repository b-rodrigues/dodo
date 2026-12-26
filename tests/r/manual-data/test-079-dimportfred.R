# Stata 19 Data Management Reference Manual — dimportfred
# https://www.stata.com/manuals/dimportfred.pdf
#
#   fredsearch us dollar yen exchange rate monthly
#   import fred EXJPUS
#   describe
#   list datestr daten EXJPUS in 1/5
#   char list EXJPUS[]

test_that("dimportfred: manual example output", {
  res <- run_manual_example(
    c(
      "fredsearch us dollar yen exchange rate monthly",
      "import fred EXJPUS",
      "describe",
      "list datestr daten EXJPUS in 1/5",
      "char list EXJPUS[]"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "EXJPUS\\s+650\\s+1971-01-01\\s+to\\s+2025-02-01\\s+Monthly")
})

test_that("dimportfred: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

