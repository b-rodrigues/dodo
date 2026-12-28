# Stata 19 Data Management Reference Manual — bcal
# https://www.stata.com/manuals/dbcal.pdf
#
# Example 1 assumes the dataset in memory has a variable mydate formatted
# %tbsimple. The entry then runs:
#   bcal check
#   bcal dir
#   bcal describe simple
#   sysuse sp500, clear
#   bcal create sp500, from(date) purpose(S&P 500 for 2001) generate(bizdate)

test_that("dbcal: manual example 1 checks, describes, and creates business calendars", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 1",
      "generate double mydate = 0",
      "format mydate %tbsimple",
      "bcal check",
      "bcal dir",
      "bcal describe simple",
      "use \"sp500.dta\", clear",
      "bcal create sp500, from(date) purpose(S&P 500 for 2001) generate(bizdate)"
    ),
    data = c("sp500"),
    files = list("simple.stbcal" = c(
      "*! version 1.0.0",
      "* simple.stbcal",
      "version 19.5",
      "purpose \"Example for manual\"",
      "dateformat dmy",
      "range 01nov2011 30nov2011",
      "centerdate 01nov2011",
      "omit dayofweek (Sa Su)",
      "omit date 24nov2011",
      "omit date 25nov2011"
    ))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "%tbsimple:\\s+defined,\\s+used\\s+by\\s+variable")
  expect_manual_output_match(res, "simple:\\s+.*simple\\.stbcal")
  expect_manual_output_match(res, "Business calendar simple \\(format %tbsimple\\):")
  expect_manual_output_match(res, "Purpose:\\s+Example for manual")
  expect_manual_output_match(res, "Range:\\s+01nov2011\\s+30nov2011")
  expect_manual_output_match(res, "Omitted:\\s+10\\s+days")
  expect_manual_output_match(res, "Included:\\s+20\\s+days")
  expect_manual_output_match(res, "Business calendar sp500 \\(format %tbsp500\\):")
  expect_manual_output_match(res, "Purpose:\\s+S&P 500 for 2001")
  expect_manual_output_match(res, "Range:\\s+02jan2001\\s+31dec2001")
  expect_manual_output_match(res, "Omitted:\\s+116\\s+days")
  expect_manual_output_match(res, "Included:\\s+248\\s+days")
  expect_manual_output_match(res, "Variable bizdate created")
})

test_that("dbcal: R oracle checks the sp500 trading-day span", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sp500")))
  expect_equal(nrow(d), 248L)
  expect_equal(min(d$date), as.Date("2001-01-02"))
  expect_equal(max(d$date), as.Date("2001-12-31"))
  # 2001 had 260 weekdays; the S&P 500 calendar omits 12 exchange holidays.
  expect_equal(length(seq(as.Date("2001-01-02"), as.Date("2001-12-31"), by = "day")) -
                  sum(weekdays(seq(as.Date("2001-01-02"), as.Date("2001-12-31"), by = "day")) %in% c("Saturday", "Sunday")) -
                  nrow(d), 12L)
})
