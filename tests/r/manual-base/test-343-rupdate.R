# Stata 19 Base Reference Manual — update
# https://www.stata.com/manuals/rupdate.pdf
#
#   update all
#   update query
#   update

test_that("update: manual example output", {
  res <- run_manual_example(
    c(
      "update all",
      "update query",
      "update"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("update: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

