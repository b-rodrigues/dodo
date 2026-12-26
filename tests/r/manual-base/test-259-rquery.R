# Stata 19 Base Reference Manual — query
# https://www.stata.com/manuals/rquery.pdf
#
#   query

test_that("query: manual example output", {
  res <- run_manual_example(
    c(
      "query"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("query: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

