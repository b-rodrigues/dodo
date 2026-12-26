# Stata 19 Customizable Tables and Collected Results Reference Manual — collect dir
# https://www.stata.com/manuals/tablescollectdir.pdf
#
# Remarks show:
#   Collections in memory
#   Current: means
#           Name    No. items
#       default     28
#         means     12
#   regressions     134

test_that("collectdir: collect dir reports collections and current collection", {
  res <- run_manual_example(
    c(
      "collect clear",
      'use "auto.dta", clear',
      "summarize mpg",
      'collect get r(mean), name(means) tags(dim1[a])',
      "collect create regressions",
      "collect dir",
      'display "CUR=" s(current)',
      "collect"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collections in memory")
  expect_manual_output_match(res, "Current: regressions")
  expect_manual_output_match(res, "Name\\s+No\\. items")
  expect_manual_output_match(res, "means")
  expect_manual_output_match(res, "regressions")
  # `collect` is a synonym for `collect dir`.
  expect_manual_output_match(res, "Collections in memory")
})
