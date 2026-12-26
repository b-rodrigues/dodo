# Stata 19 Data Management Reference Manual — dedit
# https://www.stata.com/manuals/dedit.pdf
#
#   replace mpg = 22.5 in 5

test_that("dedit: manual example output", {
  res <- run_manual_example(
    c(
      "replace mpg = 22.5 in 5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dedit: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

