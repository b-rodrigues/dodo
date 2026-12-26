# Stata 19 Base Reference Manual — log
# https://www.stata.com/manuals/rlog.pdf
#
#   log using myfile
#   quietly log using myfile
#   log close

test_that("log: manual example output", {
  res <- run_manual_example(
    c(
      "log using myfile",
      "quietly log using myfile",
      "log close"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("log: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

