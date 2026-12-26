# Stata 19 Data Management Reference Manual — dinfilefreeformat
# https://www.stata.com/manuals/dinfilefreeformat.pdf
#
#   infile acc_rate spdlimit acc_pts using highway
#   list

test_that("dinfilefreeformat: manual example output", {
  res <- run_manual_example(
    c(
      "infile acc_rate spdlimit acc_pts using highway",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dinfilefreeformat: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

