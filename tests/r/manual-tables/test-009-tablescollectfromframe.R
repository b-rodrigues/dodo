# Stata 19 Customizable Tables and Collected Results Reference Manual — collect fromframe
# https://www.stata.com/manuals/tablescollectfromframe.pdf
#
# Example 1:
#   . use https://www.stata-press.com/data/r19/college
#   . collapse (mean) mean=gpa (median) median=gpa, by(year)
#   . collect fromframe mean median
#   . collect layout (year) (result)
# Printed table:
#          mean median
#   1       2.9      3
#   2  3.066667    2.9
#   3  3.066667    3.3
#   4      3.15   3.15

test_that("collectfromframe: manual example 1 collects mean and median by year", {
  res <- run_manual_example(
    c(
      'use "college.dta", clear',
      "describe",
      "collapse (mean) mean=gpa (median) median=gpa, by(year)",
      "collect fromframe mean median",
      "collect layout (year) (result)"
    ),
    data = "college"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mean\\s+median")
  expect_manual_output_match(res, "1\\s+2\\.9\\s+3")
  expect_manual_output_match(res, "2\\s+3\\.066667\\s+2\\.9")
  expect_manual_output_match(res, "3\\s+3\\.066667\\s+3\\.3")
  expect_manual_output_match(res, "4\\s+3\\.15\\s+3\\.15")
})

test_that("collectfromframe: dimensions() restricts tagging variables", {
  res <- run_manual_example(
    c(
      'use "college.dta", clear',
      "collapse (mean) meangpa=gpa meanhour=hour (median) medgpa=gpa, by(year)",
      "collect fromframe meangpa medgpa",
      "collect clear",
      "collect fromframe meangpa medgpa, dimensions(year)",
      "collect layout (year) (result)"
    ),
    data = "college"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "meangpa\\s+medgpa")
  expect_manual_output_match(res, "1\\s+2\\.9\\s+3")
  expect_manual_output_match(res, "2\\s+3\\.066667\\s+2\\.9")
  expect_manual_output_match(res, "3\\s+3\\.066667\\s+3\\.3")
  expect_manual_output_match(res, "4\\s+3\\.15\\s+3\\.15")
})

test_that("collectfromframe: R oracle verifies the college collapse values", {
  d <- manual_read_df("college")
  expect_equal(nrow(d), 12L)
  by_year <- split(d, d$year)
  means <- vapply(by_year, function(x) mean(x$gpa), numeric(1))
  medians <- vapply(by_year, function(x) median(x$gpa), numeric(1))
  expect_equal(unname(means), c(2.9, 3.0666666667, 3.0666666667, 3.15), tolerance = 1e-6)
  expect_equal(unname(medians), c(3, 2.9, 3.3, 3.15), tolerance = 1e-6)
})
