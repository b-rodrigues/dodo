# Stata 19 Multiple-Imputation Reference Manual — mi reset
# https://www.stata.com/manuals/mimireset.pdf

test_that("mi reset resets imputed and passive values to m=0 or expression", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input pid inc",
      "1 10",
      "2 .",
      "3 .",
      "end",
      "mi set wide",
      "mi register imputed inc",
      "mi set M = 2",
      "replace _1_inc = 15000 in 2",
      "replace _1_inc = 20 in 3",
      "replace _2_inc = 25 in 2",
      "replace _2_inc = 30 in 3",
      "mi reset inc if inc == 15000",
      'display "R1_1_2=" _1_inc[2]',
      'display "R1_2_2=" _2_inc[2]',
      "mi reset inc = 0.725 if pid == 3, m(2)",
      'display "R2_1_3=" _1_inc[3]',
      'display "R2_2_3=" _2_inc[3]',
      "mi reset inc",
      'display "R3_1_3=" _1_inc[3]',
      'display "R3_2_2=" _2_inc[2]'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.na(manual_num(res, "R1_1_2")))
  expect_equal(manual_num(res, "R1_2_2"), 25, tolerance = 1e-6)
  expect_equal(manual_num(res, "R2_1_3"), 20, tolerance = 1e-6)
  expect_equal(manual_num(res, "R2_2_3"), 0.725, tolerance = 1e-6)
  expect_true(is.na(manual_num(res, "R3_1_3")))
  expect_true(is.na(manual_num(res, "R3_2_2")))
})
