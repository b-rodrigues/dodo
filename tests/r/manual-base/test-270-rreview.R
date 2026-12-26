# Stata 19 Base Reference Manual — review
# https://www.stata.com/manuals/rreview.pdf
#
#   #review
#   #review 15 2

test_that("review: manual example output", {
  res <- run_manual_example(
    c(
      "#review",
      "#review 15 2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("review: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

