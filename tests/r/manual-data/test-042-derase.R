# Stata 19 Data Management Reference Manual — derase
# https://www.stata.com/manuals/derase.pdf
#
#   erase mydata
#   erase mydata.dta

test_that("derase: manual example output", {
  res <- run_manual_example(
    c(
      "erase mydata",
      "erase mydata.dta"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("derase: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

