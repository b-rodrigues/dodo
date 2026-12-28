# Stata 19 Data Management Reference Manual — Datetime business calendars
# https://www.stata.com/manuals/ddatetimebusinesscalendars.pdf
#
# Remarks and examples, Steps 1-3 and key features:
#   infile str10 sdate float x using https://www.stata-press.com/data/r19/bcal_simple
#   list
#   generate rdate = date(sdate, "MD20Y")
#   format rdate %td
#   list
#   drop sdate
#   generate mydate = bofd("simple", rdate)
#   format mydate %tbsimple
#   assert mydate!=. if rdate!=.
#   list
#   format rdate mydate %9.0g
#   list
#   drop rdate
#   format mydate %tbsimple
#   generate tomorrow = mydate + 1
#   generate yesterday = mydate - 1
#   format tomorrow yesterday %tbsimple
#   list
#   drop tomorrow yesterday
#   generate dow = dow(dofb(mydate, "simple"))
#   list
#   drop dow

simple_stbcal <- c(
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
)

test_that("ddatetimebusinesscalendars: manual worked example with simple calendar", {
  res <- run_manual_example(
    c(
      "infile str10 sdate float x using \"bcal_simple.raw\"",
      "list",
      "generate rdate = date(sdate, \"MD20Y\")",
      "format rdate %td",
      "list",
      "drop sdate",
      "generate mydate = bofd(\"simple\", rdate)",
      "format mydate %tbsimple",
      "assert mydate!=. if rdate!=.",
      "list",
      "format rdate mydate %9.0g",
      "list",
      "drop rdate",
      "format mydate %tbsimple",
      "generate tomorrow = mydate + 1",
      "generate yesterday = mydate - 1",
      "format tomorrow yesterday %tbsimple",
      "list",
      "drop tomorrow yesterday",
      "generate dow = dow(dofb(mydate, \"simple\"))",
      "list",
      "drop dow"
    ),
    data = c("bcal_simple.raw"),
    files = list("simple.stbcal" = simple_stbcal)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(6 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+11/4/11\\s+51")
  expect_manual_output_match(res, "1\\.\\s+11/4/11\\s+51\\s+04nov2011")
  expect_manual_output_match(res, "1\\.\\s+51\\s+04nov2011\\s+04nov2011")
  expect_manual_output_match(res, "1\\.\\s+51\\s+18935\\s+3")
  expect_manual_output_match(res, "1\\.\\s+51\\s+04nov2011\\s+07nov2011\\s+03nov2011")
  expect_manual_output_match(res, "3\\.\\s+12\\s+18nov2011\\s+21nov2011\\s+17nov2011")
  expect_manual_output_match(res, "5\\.\\s+17\\s+23nov2011\\s+28nov2011\\s+22nov2011")
  expect_manual_output_match(res, "1\\.\\s+51\\s+04nov2011\\s+5")
  expect_manual_output_match(res, "3\\.\\s+12\\s+18nov2011\\s+5")
})

test_that("ddatetimebusinesscalendars: R oracle reproduces bcal_simple dates and business indices", {
  raw <- readLines(manual_asset_path("bcal_simple.raw"))
  parts <- do.call(rbind, strsplit(trimws(raw), "\\s+"))
  dates <- as.Date(parts[, 1], format = "%m/%d/%y")
  dates <- as.Date(format(dates, "20%y-%m-%d"))
  expect_equal(as.numeric(parts[, 2]), c(51, 9, 12, 4, 17, 22))
  expect_equal(dates, as.Date(c("2011-11-04", "2011-11-07", "2011-11-18",
                                "2011-11-21", "2011-11-23", "2011-11-28")))

  # Business-day index from centerdate 01nov2011, omitting Sa, Su, 24-25 Nov.
  all_days <- seq(as.Date("2011-11-01"), as.Date("2011-11-30"), by = "day")
  included <- all_days[!weekdays(all_days) %in% c("Saturday", "Sunday") &
                         !all_days %in% as.Date(c("2011-11-24", "2011-11-25"))]
  expect_equal(match(dates, included) - 1L, c(3L, 4L, 13L, 14L, 16L, 17L))
  expect_equal(length(included), 20L)
})
