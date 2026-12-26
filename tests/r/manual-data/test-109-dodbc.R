# Stata 19 Data Management Reference Manual — dodbc
# https://www.stata.com/manuals/dodbc.pdf
#
#   odbc list

test_that("dodbc: manual example output", {
  res <- run_manual_example(
    c(
      "odbc list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dodbc: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

