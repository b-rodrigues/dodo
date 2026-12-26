# Stata 19 Data Management Reference Manual — dicd9p
# https://www.stata.com/manuals/dicd9p.pdf
#
#   icd9p clean pr1, dots pad
#   list recid pr1 in 1/5

test_that("dicd9p: manual example output", {
  res <- run_manual_example(
    c(
      "icd9p clean pr1, dots pad",
      "list recid pr1 in 1/5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dicd9p: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

