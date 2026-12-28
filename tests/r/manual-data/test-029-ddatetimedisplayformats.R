# Stata 19 Data Management Reference Manual — Datetime display formats
# https://www.stata.com/manuals/ddatetimedisplayformats.pdf
#
# Manual formats for daily date 2010.01.20 and datetime 2010.01.20 15:15:30:
#   format mytdvar %tdCCYY.NN.DD                 -> 2010.01.20
#   format mytdvar %tdMonth dd, CCYY             -> January 20, 2010
#   format mytdvar %tdnn/dd/YY                   -> 1/20/10
#   format mytcvar %tcCCYY.NN.DD HH:MM           -> 2010.01.20 15:15
#   format mytcvar %tcMonth dd, CCYY hh:MM am    -> January 20, 2010 3:15 pm
#   format mytcvar %tcDay Mon DD HH:MM:SS CCYY   -> Wed Jan 20 15:15:30 2010

test_that("ddatetimedisplayformats: manual examples display dates and datetimes", {
  res <- run_manual_example(
    c(
      "set obs 1",
      "generate mytdvar = mdy(1, 20, 2010)",
      "generate double mytcvar = clock(\"2010-01-20 15:15:30\", \"YMDhms\")",
      "format mytdvar %tdCCYY.NN.DD",
      "list mytdvar",
      "format mytdvar %tdMonth dd, CCYY",
      "list mytdvar",
      "format mytdvar %tdnn/dd/YY",
      "list mytdvar",
      "format mytcvar %tcCCYY.NN.DD HH:MM",
      "list mytcvar",
      "format mytcvar %tcMonth dd, CCYY hh:MM am",
      "list mytcvar",
      "format mytcvar %tcDay Mon DD HH:MM:SS CCYY",
      "list mytcvar"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "2010\\.01\\.20")
  expect_manual_output_match(res, "January 20, 2010")
  expect_manual_output_match(res, "1/20/10")
  expect_manual_output_match(res, "2010\\.01\\.20 15:15")
  expect_manual_output_match(res, "January 20, 2010 3:15 pm")
  expect_manual_output_match(res, "Wed Jan 20 15:15:30 2010")
})

test_that("ddatetimedisplayformats: R oracle validates the calendar values", {
  d <- as.Date("2010-01-20")
  expect_equal(format(d, "%Y.%m.%d"), "2010.01.20")
  expect_equal(format(d, "%B %d, %Y"), "January 20, 2010")
  expect_equal(format(d, "%m/%d/%y"), "01/20/10")
  # Stata's %tdnn omits the leading zero.
  expect_equal(paste0(as.integer(format(d, "%m")), "/",
                      format(d, "%d/%y")), "1/20/10")
  ts <- as.POSIXct("2010-01-20 15:15:30", tz = "UTC")
  expect_equal(format(ts, "%Y.%m.%d %H:%M"), "2010.01.20 15:15")
  expect_equal(tolower(format(ts, "%B %d, %Y %I:%M %p")),
               "january 20, 2010 03:15 pm")
  expect_equal(format(ts, "%a %b %d %H:%M:%S %Y"), "Wed Jan 20 15:15:30 2010")
})
