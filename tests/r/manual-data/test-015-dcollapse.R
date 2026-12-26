# Stata 19 Data Management Reference Manual — collapse
# https://www.stata.com/manuals/dcollapse.pdf
#
# Example 1:
#   use "college.dta"
#   describe
#   list, sep(4)
#   collapse (p25) gpa [fw=number], by(year)
#   use "college.dta", clear
#   collapse gpa hour [fw=number], by(year)
#   list
#   use "college.dta", clear
#   collapse (mean) gpa hour (median) medgpa=gpa medhour=hour [fw=num], by(year)
#   list
#   use "college.dta", clear
#   collapse (count) gpa hour (min) mingpa=gpa minhour=hour [fw=num], by(year)
#   list
#   use "college.dta", clear
#   replace gpa = . in 2/4
#   list, sep(4)
#   collapse gpa hour [fw=num], by(year)
#   list
#   use "college.dta", clear
#   replace gpa = . in 2/4
#   collapse (mean) gpa hour [fw=num], by(year) cw
#   list

test_that("dcollapse: manual example 1 weighted and unweighted collapses", {
  res <- run_manual_example(
    c(
      "use \"college.dta\"",
      "describe",
      "list, sep(4)",
      "collapse (p25) gpa [fw=number], by(year)",
      "use \"college.dta\", clear",
      "collapse gpa hour [fw=number], by(year)",
      "list",
      "use \"college.dta\", clear",
      "collapse (mean) gpa hour (median) medgpa=gpa medhour=hour [fw=num], by(year)",
      "list",
      "use \"college.dta\", clear",
      "collapse (count) gpa hour (min) mingpa=gpa minhour=hour [fw=num], by(year)",
      "list",
      "use \"college.dta\", clear",
      "replace gpa = . in 2/4",
      "list, sep(4)",
      "collapse gpa hour [fw=num], by(year)",
      "list",
      "use \"college.dta\", clear",
      "replace gpa = . in 2/4",
      "collapse (mean) gpa hour [fw=num], by(year) cw",
      "list"
    ),
    data = c("college")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+12")
  expect_manual_output_match(res, "1\\.\\s+3\\.2\\s+30\\s+1\\s+3")
  expect_manual_output_match(res, "1\\.\\s+1\\s+2\\.788889\\s+29\\.44444")
  expect_manual_output_match(res, "4\\.\\s+4\\s+3\\.257143\\s+31\\.71428")
  expect_manual_output_match(res, "1\\.\\s+1\\s+2\\.788889\\s+29\\.44444\\s+2\\.8\\s+29")
  expect_manual_output_match(res, "1\\.\\s+1\\s+18\\s+18\\s+2\\.1\\s+28")
  expect_manual_output_match(res, "1\\.\\s+1\\s+3\\.2\\s+29\\.44444")
  expect_manual_output_match(res, "1\\.\\s+1\\s+3\\.2\\s+30")
})

test_that("dcollapse: R oracle reproduces college weighted means", {
  d <- manual_read_df("college")
  expect_equal(nrow(d), 12L)
  expect_equal(names(d), c("gpa", "hour", "year", "number"))
  wmean <- tapply(seq_len(nrow(d)), d$year, function(i) {
    sum(d$gpa[i] * d$number[i]) / sum(d$number[i])
  })
  expect_equal(as.numeric(wmean), c(2.788889, 2.991667, 3.233333, 3.257143),
               tolerance = 1e-6)
  wcount <- tapply(d$number, d$year, sum)
  expect_equal(as.numeric(wcount), c(18, 12, 9, 7))
  whour <- tapply(seq_len(nrow(d)), d$year, function(i) {
    sum(d$hour[i] * d$number[i]) / sum(d$number[i])
  })
  expect_equal(as.numeric(whour), c(29.44444, 31.83333, 32.11111, 31.71428),
               tolerance = 1e-5)
})
