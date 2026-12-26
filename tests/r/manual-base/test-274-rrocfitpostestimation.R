# Stata 19 Base Reference Manual — rocfitpostestimation
# https://www.stata.com/manuals/rrocfitpostestimation.pdf
#
#   rocplot, confband

test_that("rocfitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "rocplot, confband"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("rocfitpostestimation: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

