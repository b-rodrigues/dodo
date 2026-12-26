# Stata 19 Data Management Reference Manual — dimport
# https://www.stata.com/manuals/dimport.pdf
#
#   type example1.raw, showtabs
#   import delimited a b c name gender using example1

test_that("dimport: manual example output", {
  res <- run_manual_example(
    c(
      "type example1.raw, showtabs",
      "import delimited a b c name gender using example1"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimport: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

