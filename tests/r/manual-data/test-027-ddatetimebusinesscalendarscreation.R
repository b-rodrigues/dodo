# Stata 19 Data Management Reference Manual — Datetime business calendars creation
# https://www.stata.com/manuals/ddatetimebusinesscalendarscreation.pdf
#
# Remarks and examples:
#   sysdir
#   bcal load calname

test_that("ddatetimebusinesscalendarscreation: sysdir reports the search directories", {
  res <- run_manual_example("sysdir")
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "STATA:")
  expect_manual_output_match(res, "BASE:")
  expect_manual_output_match(res, "SITE:")
  expect_manual_output_match(res, "PLUS:")
  expect_manual_output_match(res, "PERSONAL:")
  expect_manual_output_match(res, "OLDPLACE:")
})

test_that("ddatetimebusinesscalendarscreation: bcal load reloads a calendar file", {
  skip("bcal load is a debugging command whose output depends on the local calendar file")
})
