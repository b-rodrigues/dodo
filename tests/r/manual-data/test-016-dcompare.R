# Stata 19 Data Management Reference Manual — compare
# https://www.stata.com/manuals/dcompare.pdf
#
# Example 1:
#   use "fullauto.dta"
#   compare rep77 rep78

test_that("dcompare: manual example 1 summarizes differences and missingness", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "compare rep77 rep78"
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "rep77<rep78\\s+16\\s+-3\\s+-1\\.3125\\s+-1")
  expect_manual_output_match(res, "rep77=rep78\\s+43")
  expect_manual_output_match(res, "rep77>rep78\\s+7\\s+1\\s+1\\s+1")
  expect_manual_output_match(res, "Jointly defined\\s+66\\s+-3\\s+-?\\.?2121212\\s+1")
  expect_manual_output_match(res, "rep77 missing only\\s+3")
  expect_manual_output_match(res, "Jointly missing\\s+5")
  expect_manual_output_match(res, "Total\\s+74")
})

test_that("dcompare: R oracle reproduces the rep77/rep78 comparison table", {
  d <- manual_read_df("fullauto")
  r77 <- d$rep77
  r78 <- d$rep78
  expect_equal(sum(r77 < r78, na.rm = TRUE), 16L)
  expect_equal(sum(r77 == r78, na.rm = TRUE), 43L)
  expect_equal(sum(r77 > r78, na.rm = TRUE), 7L)
  expect_equal(sum(!is.na(r77) & !is.na(r78)), 66L)
  expect_equal(sum(is.na(r77) & !is.na(r78)), 3L)
  expect_equal(sum(is.na(r77) & is.na(r78)), 5L)
  expect_equal(nrow(d), 74L)
  diffs <- r77 - r78
  expect_equal(min(diffs, na.rm = TRUE), -3)
  expect_equal(max(diffs, na.rm = TRUE), 1)
  expect_equal(mean(diffs, na.rm = TRUE), -0.2121212, tolerance = 1e-7)
  less <- diffs[r77 < r78 & !is.na(r77) & !is.na(r78)]
  expect_equal(length(less), 16L)
  expect_equal(mean(less), -1.3125)
})
