# Stata 19 Customizable Tables and Collected Results Reference Manual — collect copy
# https://www.stata.com/manuals/tablescollectcopy.pdf
#
# Quick start:
#   collect copy c1 c2
#   collect copy c1 c2, replace
# Stored results: s(current) name of current collection.

test_that("collectcopy: copy a collection and make the copy current", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), name(c1) tags(dim1[a])",
      "collect copy c1 c2",
      'display "CUR=" s(current)',
      "collect dir",
      "collect layout (dim1) (result[mean])",
      "collect copy c1 c2, replace",
      'display "CUR2=" s(current)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "c2")
  expect_manual_output_match(res, "c1")
  expect_manual_output_match(res, "c2")
  expect_manual_output_match(res, "21\\.2973")
  expect_equal(manual_tag(res, "CUR2"), "c2")
})
