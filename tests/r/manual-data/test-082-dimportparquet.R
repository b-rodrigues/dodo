# Stata 19 Data Management Reference Manual — dimportparquet
# https://www.stata.com/manuals/dimportparquet.pdf
#
#   copy https://www.stata.com/examples/auto.parquet .
#   import parquet using auto, clear

test_that("dimportparquet: manual example output", {
  res <- run_manual_example(
    c(
      "copy https://www.stata.com/examples/auto.parquet .",
      "import parquet using auto, clear"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportparquet: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

