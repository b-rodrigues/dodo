# Stata 19 Multiple-Imputation Reference Manual — mi update
# https://www.stata.com/manuals/mimiupdate.pdf

test_that("mi update detects dropped obs, changed missingness, and dropped vars across styles", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id sex farmincome",
      "1 0 100",
      "2 0 .",
      "3 1 50",
      "end",
      "mi set wide",
      "mi register imputed farmincome",
      "mi set M = 2",
      "replace _1_farmincome = 10 in 2",
      "replace _2_farmincome = 20 in 2",
      "replace farmincome = 0 in 2",
      "mi update",
      'display "MISS_AFTER=" _mi_miss[2]',
      'display "W1_AFTER=" _1_farmincome[2]',
      'display "W2_AFTER=" _2_farmincome[2]',
      "mi convert flong, clear",
      "drop if sex == 1",
      "mi update",
      'display "FLONG_N=" _N'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "MISS_AFTER"), 0)
  expect_equal(manual_num(res, "W1_AFTER"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "W2_AFTER"), 0, tolerance = 1e-6)
  expect_manual_output_match(res, "1 m=0 obs now marked as complete")
  expect_equal(manual_num(res, "FLONG_N"), 6)
})
