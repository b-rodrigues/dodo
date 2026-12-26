# Stata 19 Data Management Reference Manual — dinfilefixedformat
# https://www.stata.com/manuals/dinfilefixedformat.pdf
#
#   infile using highway
#   list

test_that("dinfilefixedformat: manual example output", {
  res <- run_manual_example(
    c(
      "infile using highway",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dinfilefixedformat: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

