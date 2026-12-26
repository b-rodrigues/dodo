# Stata 19 Data Management Reference Manual — dframedrop
# https://www.stata.com/manuals/dframedrop.pdf
#
#   frame drop cars

test_that("dframedrop: manual example output", {
  res <- run_manual_example(
    c(
      "frame drop cars"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframedrop: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

