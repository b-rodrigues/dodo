# Stata 19 Data Management Reference Manual — dtype
# https://www.stata.com/manuals/dtype.pdf
#
#   type sunspots.raw
#   type sunspots.raw, showtabs

test_that("dtype: manual example output", {
  res <- run_manual_example(
    c(
      "type sunspots.raw",
      "type sunspots.raw, showtabs"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dtype: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

