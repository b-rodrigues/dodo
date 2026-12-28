# Stata 19 Customizable Tables and Collected Results Reference Manual — collect create
# https://www.stata.com/manuals/tablescollectcreate.pdf
#
# Syntax: collect create newcname [ , replace ]
# Stored results: s(current) name of current collection.

test_that("collectcreate: create a new collection and make it current", {
  res <- run_manual_example(
    c(
      "collect create c1",
      'display "CUR=" s(current)',
      "collect create c1, replace",
      'display "CUR2=" s(current)',
      "collect create c2",
      'display "CUR3=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "c1")
  expect_equal(manual_tag(res, "CUR2"), "c1")
  expect_equal(manual_tag(res, "CUR3"), "c2")
  expect_manual_output_match(res, "Collections in memory")
  expect_manual_output_match(res, "Current: c2")
})
