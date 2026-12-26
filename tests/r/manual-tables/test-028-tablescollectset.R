# Stata 19 Customizable Tables and Collected Results Reference Manual — collect set
# https://www.stata.com/manuals/tablescollectset.pdf
#
# Quick start: collect set c1
# Stored results: s(current) name of current collection.

test_that("collectset: set the current collection", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create c2",
      "collect set c1",
      'display "CUR=" s(current)',
      "collect dir",
      "collect set c2",
      'display "CUR2=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "c1")
  expect_equal(manual_tag(res, "CUR2"), "c2")
  expect_manual_output_match(res, "Current: c1")
  expect_manual_output_match(res, "Current: c2")
})
