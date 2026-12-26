# Stata 19 Customizable Tables and Collected Results Reference Manual — collect clear
# https://www.stata.com/manuals/tablescollectclear.pdf
#
# Description: collect clear clears all collection information from memory;
# clear collect is a synonym.

test_that("collectclear: collect clear and clear collect clear collections in memory", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create c2",
      "collect clear",
      "collect dir",
      "collect create fresh",
      'display "CUR=" s(current)',
      "clear collect",
      "collect create fresh2",
      'display "CUR2=" s(current)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collections in memory")
  expect_equal(manual_tag(res, "CUR"), "fresh")
  expect_equal(manual_tag(res, "CUR2"), "fresh2")
})
