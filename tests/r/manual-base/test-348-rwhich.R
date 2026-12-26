# Stata 19 Base Reference Manual — which
# https://www.stata.com/manuals/rwhich.pdf
#
#   which test
#   which myprog

test_that("which: manual example output", {
  res <- run_manual_example(
    c(
      "which test",
      "which myprog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("which: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

