# Stata 19 Data Management Reference Manual — frames describe
# https://www.stata.com/manuals/dframesdescribe.pdf
#
# Example 1: Describe frames in memory
#   clear frames
#   sysuse census
#   frame rename default census
#   frame create housing
#   frame change housing
#   use https://www.stata-press.com/data/r19/hsng
#   frames describe
#   frames describe state region pop*
#   frames describe pop*, frames(housing)
#   frames describe, frames(housing) short
# Example 2: Describe frames in a file
#   frames save censuses, frames(housing census) replace
#   clear all
#   frames describe using censuses

describe_setup <- c(
  "clear frames",
  "use \"census.dta\"",
  "frame rename default census",
  "frame create housing",
  "frame change housing",
  "use \"hsng.dta\""
)

test_that("dframesdescribe: manual example 1 describes all frames in memory", {
  res <- run_manual_example(c(describe_setup, "frames describe"),
                            data = c("census", "hsng"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Frame:\\s+census")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "Observations:\\s+50\\s+1980 Census data by state")
  expect_manual_output_match(res, "Variables:\\s+13")
  expect_manual_output_match(res, "state\\s+str14\\s+%-14s\\s+State")
  expect_manual_output_match(res, "region\\s+int\\s+%-8\\.0g\\s+cenreg\\s+Census region")
  expect_manual_output_match(res, "popurban\\s+long\\s+%12\\.0gc\\s+Urban population")
  expect_manual_output_match(res, "medage\\s+float\\s+%9\\.2f\\s+Median age")
  expect_manual_output_match(res, "division\\s+int\\s+%8\\.0g\\s+division\\s+Census division")
  expect_manual_output_match(res, "popden\\s+int\\s+%6\\.1f\\s+Pop/sq\\. mile")
  expect_manual_output_match(res, "hsngval\\s+long\\s+%9\\.2f\\s+Median hsng value")
  expect_manual_output_match(res, "Sorted by:\\s+state")
})

test_that("dframesdescribe: manual example 1 restricts variables and options", {
  res <- run_manual_example(c(
    describe_setup,
    "frames describe state region pop*",
    "frames describe pop*, frames(housing)",
    "frames describe, frames(housing) short"
  ), data = c("census", "hsng"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "state\\s+str14\\s+%-14s\\s+State")
  expect_manual_output_match(res, "poplt5\\s+long\\s+%12\\.0gc\\s+Pop, < 5 year")
  expect_manual_output_match(res, "popgrow\\s+float\\s+%6\\.1f\\s+Pop\\. growth 1970-80")
  expect_manual_output_match(res, "popden\\s+int\\s+%6\\.1f\\s+Pop/sq\\. mile")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "Sorted by:\\s+state")
})

test_that("dframesdescribe: manual example 2 describes saved frames in file order", {
  res <- run_manual_example(c(
    describe_setup,
    "frames save censuses, frames(housing census) replace",
    "clear all",
    "frames describe using censuses"
  ), data = c("census", "hsng"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file censuses\\.dtas saved")
  expect_manual_output_match(res, "Frame:\\s+housing")
  expect_manual_output_match(res, "Frame:\\s+census")
})

test_that("dframesdescribe: R oracle confirms the census and housing data dimensions", {
  census <- manual_read_df("census")
  hsng <- manual_read_df("hsng")
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(hsng), c(50L, 12L))
  expect_true(all(c("state", "state2", "region", "pop", "poplt5", "pop5_17",
                    "pop18p", "pop65p", "popurban", "medage", "death",
                    "marriage", "divorce") %in% names(census)))
  expect_true(all(c("state", "division", "region", "pop", "popgrow", "popden",
                    "pcturban", "faminc", "hsng", "hsnggrow", "hsngval",
                    "rent") %in% names(hsng)))
})
