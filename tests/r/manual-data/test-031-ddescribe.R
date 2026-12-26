# Stata 19 Data Management Reference Manual — describe
# https://www.stata.com/manuals/ddescribe.pdf
#
# Example 1:
#   use "states.dta"
#   describe, numbers

test_that("ddescribe: manual example 1 prints numbered variable descriptions", {
  res <- run_manual_example(
    c(
      "use \"states.dta\"",
      "describe, numbers"
    ),
    data = c("states")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+50\\s+State data")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "1\\.\\s+state\\s+str8\\s+%9s")
  expect_manual_output_match(res, "2\\.\\s+region\\s+int\\s+%8\\.0g\\s+reg\\s+Census Region")
  expect_manual_output_match(res, "3\\.\\s+median~e\\s+float\\s+%9\\.0g\\s+Median Age")
  expect_manual_output_match(res, "4\\.\\s+marria~e\\s+long\\s+%12\\.0g\\s+Marriages per 100,000")
  expect_manual_output_match(res, "5\\.\\s+divorc~e\\s+long\\s+%12\\.0g\\s+Divorces per 100,000")
})

test_that("ddescribe: R oracle validates the states dataset metadata", {
  d <- manual_read_df("states")
  expect_equal(nrow(d), 50L)
  expect_equal(ncol(d), 5L)
  expect_equal(names(d), c("state", "region", "median_age", "marriage_rate",
                           "divorce_rate"))
  raw <- haven::read_dta(manual_data_path("states"))
  expect_equal(attr(raw, "label"), "State data")
  expect_equal(attr(raw$region, "label"), "Census Region")
  expect_equal(attr(raw$region, "labels"),
               c(`N. Centr` = 1, `N. East` = 2, South = 3, West = 4))
})
