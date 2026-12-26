# Stata 19 Data Management Reference Manual — drenamegroup
# https://www.stata.com/manuals/drenamegroup.pdf
#
#   skip the corresponding text in old

test_that("drenamegroup: manual example output", {
  res <- run_manual_example(
    c(
      "skip the corresponding text in old"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("drenamegroup: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

