# Stata 19 Data Management Reference Manual — Datetime durations
# https://www.stata.com/manuals/ddatetimedurations.pdf
#
# Example 1: Ages
#   use "ages.dta"
#   describe
#   list, abbreviate(12)
#   generate dob = date(str_dob, "DMY")
#   generate end_date = date(str_end_date, "DMY")
#   format dob end_date %td
#   list str_dob dob str_end_date end_date, abbreviate(12)
#   generate age = age(dob, end_date)
#   generate double fage = age_frac(dob, end_date)
#   format fage %12.0g
#   list dob end_date age fage

test_that("ddatetimedurations: manual example 1 computes ages and fractional ages", {
  res <- run_manual_example(
    c(
      "use \"ages.dta\"",
      "describe",
      "list, abbreviate(12)",
      "generate dob = date(str_dob, \"DMY\")",
      "generate end_date = date(str_end_date, \"DMY\")",
      "format dob end_date %td",
      "list str_dob dob str_end_date end_date, abbreviate(12)",
      "generate age = age(dob, end_date)",
      "generate double fage = age_frac(dob, end_date)",
      "format fage %12.0g",
      "list dob end_date age fage"
    ),
    data = c("ages")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+28/8/1967\\s+27/8/2019")
  expect_manual_output_match(res, "1\\.\\s+28/8/1967\\s+28aug1967\\s+27/8/2019\\s+27aug2019")
  expect_manual_output_match(res, "1\\.\\s+28aug1967\\s+27aug2019\\s+51\\s+51\\.99726027")
  expect_manual_output_match(res, "2\\.\\s+28aug1967\\s+28aug2019\\s+52\\s+52\\b")
  expect_manual_output_match(res, "3\\.\\s+28aug1967\\s+29aug2019\\s+52\\s+52\\.00273224")
  expect_manual_output_match(res, "4\\.\\s+28aug1967\\s+28aug2020\\s+53\\s+53\\b")
  expect_manual_output_match(res, "5\\.\\s+28aug1967\\s+29aug2020\\s+53\\s+53\\.00273973")
})

test_that("ddatetimedurations: R oracle reproduces the ages example values", {
  d <- manual_read_df("ages")
  expect_equal(nrow(d), 5L)
  dob <- as.Date(d$str_dob, format = "%d/%m/%Y")
  end <- as.Date(d$str_end_date, format = "%d/%m/%Y")
  expect_equal(dob, rep(as.Date("1967-08-28"), 5))
  expect_equal(end, as.Date(c("2019-08-27", "2019-08-28", "2019-08-29",
                              "2020-08-28", "2020-08-29")))
  elapsed <- as.numeric(end - dob)
  expect_equal(elapsed, c(18992, 18993, 18994, 19359, 19360))
  age_years <- function(birth, when) {
    years <- as.integer(format(when, "%Y")) - as.integer(format(birth, "%Y"))
    years - (format(when, "%m%d") < format(birth, "%m%d"))
  }
  expect_equal(age_years(dob, end), c(51L, 52L, 52L, 53L, 53L))
})
