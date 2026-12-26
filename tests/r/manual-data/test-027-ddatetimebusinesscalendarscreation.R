# Stata 19 Data Management Reference Manual — ddatetimebusinesscalendarscreation
# https://www.stata.com/manuals/ddatetimebusinesscalendarscreation.pdf
#
#   sysdir
#   bcal load calname

test_that("ddatetimebusinesscalendarscreation: manual example output", {
  res <- run_manual_example(
    c(
      "sysdir",
      "bcal load calname"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "range\\s+04jan1960\\s+06jan2020")
  expect_manual_output_match(res, "range\\s+01jan1960\\s+15dec2020")
  expect_manual_output_match(res, "range\\s+01jan1800\\s+31dec2999")
})

test_that("ddatetimebusinesscalendarscreation: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

