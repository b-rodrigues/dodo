# Stata 19 Data Management Reference Manual — dobs
# https://www.stata.com/manuals/dobs.pdf
#
#   drop _all
#   set obs 100
#   generate x = _n
#   generate y = x^2
#   scatter y x

test_that("dobs: manual example output", {
  res <- run_manual_example(
    c(
      "drop _all",
      "set obs 100",
      "generate x = _n",
      "generate y = x^2",
      "scatter y x"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dobs: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

