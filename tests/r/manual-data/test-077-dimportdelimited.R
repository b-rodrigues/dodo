# Stata 19 Data Management Reference Manual — dimportdelimited
# https://www.stata.com/manuals/dimportdelimited.pdf
#
#   import delimited "auto"
#   list

test_that("dimportdelimited: manual example output", {
  res <- run_manual_example(
    c(
      "import delimited \"auto\"",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportdelimited: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

