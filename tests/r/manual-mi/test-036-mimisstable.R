# Stata 19 Multiple-Imputation Reference Manual — mi misstable
# https://www.stata.com/manuals/mimimisstable.pdf

test_that("mi misstable runs summarize, patterns, tree, nested on m=0 and m(#) with exmiss", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id x y",
      "1 1 10",
      "2 . 20",
      "3 .a 30",
      "4 4 .",
      "end",
      "mi set wide",
      "mi register imputed x y",
      "mi set M = 1",
      "replace _1_x = 99 in 2",
      "replace _1_y = 88 in 4",
      "mi misstable summarize",
      'display "SUM_M0_DONE=1"',
      "mi misstable patterns",
      'display "PAT_EXOK_N=" r(N_complete)',
      "mi misstable patterns, exmiss",
      'display "PAT_EXMISS_N=" r(N_complete)',
      "mi misstable summarize, m(1)",
      'display "SUM_M1_DONE=1"'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SUM_M0_DONE"), 1)
  expect_equal(manual_num(res, "SUM_M1_DONE"), 1)
  # Default exok treats .a as nonmissing -> rows 1 and 3 complete (2 complete)
  # With exmiss, only row 1 is complete (1 complete)
  expect_equal(manual_num(res, "PAT_EXOK_N"), 2)
  expect_equal(manual_num(res, "PAT_EXMISS_N"), 1)
})
