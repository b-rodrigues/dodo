# Stata 19 Data Management Reference Manual — dcollapse
# https://www.stata.com/manuals/dcollapse.pdf
#
#   use "college.dta"
#   describe
#   list, sep(4)
#   collapse (p25) gpa [fw=number], by(year)
#   use "college,.dta", clear
#   collapse gpa hour [fw=number], by(year)
#   list
#   use "college,.dta", clear
#   collapse (mean) gpa hour (median) medgpa=gpa medhour=hour [fw=num], by(year)
#   list
#   use "college,.dta", clear
#   collapse (count) gpa hour (min) mingpa=gpa minhour=hour [fw=num], by(year)
#   list
#   use "college,.dta", clear
#   replace gpa = . in 2/4
#   list, sep(4)
#   collapse gpa hour [fw=num], by(year)
#   list
#   use "college,.dta", clear
#   replace gpa = . in 2/4
#   collapse (mean) gpa hour [fw=num], by(year) cw
#   list

test_that("dcollapse: manual example output", {
  res <- run_manual_example(
    c(
      "use \"college.dta\"",
      "describe",
      "list, sep(4)",
      "collapse (p25) gpa [fw=number], by(year)",
      "use \"college,.dta\", clear",
      "collapse gpa hour [fw=number], by(year)",
      "list",
      "use \"college,.dta\", clear",
      "collapse (mean) gpa hour (median) medgpa=gpa medhour=hour [fw=num], by(year)",
      "list",
      "use \"college,.dta\", clear",
      "collapse (count) gpa hour (min) mingpa=gpa minhour=hour [fw=num], by(year)",
      "list",
      "use \"college,.dta\", clear",
      "replace gpa = . in 2/4",
      "list, sep(4)",
      "collapse gpa hour [fw=num], by(year)",
      "list",
      "use \"college,.dta\", clear",
      "replace gpa = . in 2/4",
      "collapse (mean) gpa hour [fw=num], by(year) cw",
      "list"
    )
    , data = c("college", "college,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcollapse: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("college")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 12L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

