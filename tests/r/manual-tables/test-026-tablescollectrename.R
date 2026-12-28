# Stata 19 Customizable Tables and Collected Results Reference Manual — collect rename
# https://www.stata.com/manuals/tablescollectrename.pdf
#
# Remarks example:
#   . collect rename default means
# Now the collection named default is called means.
# Stored results: s(current) name of current collection.

test_that("collectrename: rename a collection and report current collection", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      "collect rename default means",
      'display "CUR=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "means")
  expect_manual_output_match(res, "Collections in memory")
  expect_manual_output_match(res, "Current: means")
  expect_manual_output_no_match(res, "\\bdefault\\b")
})

test_that("collectrename: replace overwrites an existing collection name", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create collection1",
      "collect rename c1 collection1, replace",
      'display "CUR=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "collection1")
  expect_manual_output_no_match(res, "\\bc1\\b")
})
