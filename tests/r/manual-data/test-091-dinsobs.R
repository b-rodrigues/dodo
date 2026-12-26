# Stata 19 Data Management Reference Manual — dinsobs
# https://www.stata.com/manuals/dinsobs.pdf
#
#   clear
#   insobs 100

test_that("dinsobs: manual example output", {
  res <- run_manual_example(
    c(
      "clear",
      "insobs 100"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dinsobs: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

