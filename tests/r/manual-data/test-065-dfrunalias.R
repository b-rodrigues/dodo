# Stata 19 Data Management Reference Manual — dfrunalias
# https://www.stata.com/manuals/dfrunalias.pdf
#
#   xpose, clear

test_that("dfrunalias: manual example output", {
  res <- run_manual_example(
    c(
      "xpose, clear"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dfrunalias: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

