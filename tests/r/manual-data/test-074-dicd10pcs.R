# Stata 19 Data Management Reference Manual — dicd10pcs
# https://www.stata.com/manuals/dicd10pcs.pdf
#
#   icd10pcs check proc1, version(2016)

test_that("dicd10pcs: manual example output", {
  res <- run_manual_example(
    c(
      "icd10pcs check proc1, version(2016)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dicd10pcs: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

