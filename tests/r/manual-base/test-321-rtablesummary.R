# Stata 19 Base Reference Manual — tablesummary
# https://www.stata.com/manuals/rtablesummary.pdf
#
#   use "nhanes2l.dta"
#   table region, statistic(mean bmi)
#   table region, stat(mean bmi) stat(min bmi) stat(max bmi)
#   table (result) (region), stat(mean bmi) stat(median bmi) stat(sd bmi) stat(min bmi) stat(max bmi)
#   table (result) (region), stat(mean age bmi bpsystol)
#   table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat) statistic(mean bpsystol)
#   table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat) statistic(mean bpsystol) style(table-1)
#   table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat ) statistic(mean bpsystol) style(table-1) nformat(%6.2f mean)
#   table (var) (region), stat(fvfreq diabetes) statistic(fvpercent diabetes) statistic(mean age bmi) statistic(sd age bmi) statistic(fvfreq hlthstat) statistic(fvpercent hlthstat) statistic(mean bpsystol) statistic(sd bpsystol) style(table-1) nformat(%6.2f mean sd)

test_that("tablesummary: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table region, statistic(mean bmi)",
      "table region, stat(mean bmi) stat(min bmi) stat(max bmi)",
      "table (result) (region), stat(mean bmi) stat(median bmi) stat(sd bmi) stat(min bmi) stat(max bmi)",
      "table (result) (region), stat(mean age bmi bpsystol)",
      "table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat) statistic(mean bpsystol)",
      "table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat) statistic(mean bpsystol) style(table-1)",
      "table (var) (region), statistic(fvpercent diabetes) statistic(mean age bmi) statistic(fvpercent hlthstat ) statistic(mean bpsystol) style(table-1) nformat(%6.2f mean)",
      "table (var) (region), stat(fvfreq diabetes) statistic(fvpercent diabetes) statistic(mean age bmi) statistic(sd age bmi) statistic(fvfreq hlthstat) statistic(fvpercent hlthstat) statistic(mean bpsystol) statistic(sd bpsystol) style(table-1) nformat(%6.2f mean sd)"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "NE\\s+25\\.57535\\s+15\\.36715\\s+57\\.10803")
  expect_manual_output_match(res, "MW\\s+25\\.51936\\s+14\\.1351\\s+61\\.1297")
  expect_manual_output_match(res, "S\\s+25\\.63317\\s+12\\.3856\\s+55\\.43552")
  expect_manual_output_match(res, "W\\s+25\\.42299\\s+15\\.69046\\s+54\\.05056")
})

test_that("tablesummary: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

