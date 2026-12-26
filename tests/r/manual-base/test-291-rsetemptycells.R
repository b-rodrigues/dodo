# Stata 19 Base Reference Manual — setemptycells
# https://www.stata.com/manuals/rsetemptycells.pdf
#
#   use "auto.dta", clear
#   regress mpg rep78#foreign, baselevels
#   set emptycells drop
#   query, other
#   regress mpg rep78#foreign, baselevels
#   set emptycells drop, permanently

test_that("setemptycells: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg rep78#foreign, baselevels",
      'display "EB_COLS_KEEP=" colsof(e(b))',
      "set emptycells drop",
      "query, other",
      "regress mpg rep78#foreign, baselevels",
      'display "EB_COLS_DROP=" colsof(e(b))'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(sum(grepl("Number of obs\\s+=\\s+69", res$lines)), 2L, info = res$output)
  expect_manual_output_match(res, "set emptycells\\s+drop")
  expect_equal(sum(grepl("1#Foreign\\s+0\\s+\\(empty\\)", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("2#Foreign\\s+0\\s+\\(empty\\)", res$lines)), 1L, info = res$output)
  expect_equal(manual_num(res, "EB_COLS_KEEP"), 11)
  expect_equal(manual_num(res, "EB_COLS_DROP"), 9)
})

test_that("setemptycells: permanently option", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set emptycells drop, permanently",
      "query, other",
      "regress mpg rep78#foreign, baselevels",
      'display "EB_COLS_PERM=" colsof(e(b))'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "set emptycells\\s+drop")
  expect_equal(sum(grepl("Number of obs\\s+=\\s+69", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("1#Foreign\\s+0\\s+\\(empty\\)", res$lines)), 0L, info = res$output)
  expect_equal(sum(grepl("2#Foreign\\s+0\\s+\\(empty\\)", res$lines)), 0L, info = res$output)
  expect_equal(manual_num(res, "EB_COLS_PERM"), 9)
})
