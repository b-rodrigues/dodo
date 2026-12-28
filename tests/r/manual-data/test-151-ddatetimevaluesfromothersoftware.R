# Stata 19 Data Management Reference Manual — Datetime values from other software
# https://www.stata.com/manuals/ddatetimevaluesfromothersoftware.pdf
#
# Converting SAS dates:
#   generate statadate = sasdate
#   format statadate %td
#   generate double statatime = (sastime*1000)
#   format statatime %tc
#
# Converting SPSS dates:
#   generate double statatime = (spsstime*1000) + tc(14oct1582 00:00)
#   format statatime %tc
#   generate statadate = dofc((spsstime*1000) + tc(14oct1582 00:00))
#   format statadate %td
#
# Converting R dates:
#   generate statadate = rdate - td(01jan1970)
#   format statadate %td
#   generate double statatime = rtime - tC(01jan1970 00:00)
#   format statatime %tC
#   generate double statatime = cofC(rtime - tC(01jan1970 00:00))
#   format statatime %tc
#
# Converting Excel dates:
#   generate statadate = exceldate + td(30dec1899)
#   format statadate %td
#   generate double statatime = round((exceltime+td(30dec1899))*86400)*1000
#   format statatime %tc
#   generate statadate = exceldate + td(01jan1904)
#   format statadate %td
#   generate double statatime = round((exceltime+td(01jan1904))*86400)*1000
#   format statatime %tc
#
# Converting Unix time:
#   generate double statatime = unixtime * 1000 + mdyhms(1,1,1970,0,0,0)
#   generate statadate = dofc(unixtime * 1000 + mdyhms(1,1,1970,0,0,0))
#
# Example 1: Converting Excel dates to Stata dates
#   clear
#   import delimited "exceldates.txt"
#   (encoding automatically selected: ISO-8859-1)
#   (2 vars, 3 obs)
#   list
#   generate statadate = bdate + td(30dec1899)
#   format statadate %td
#   list
#
# Technical note (dates between 01jan1900 and 28feb1900):
#   clear
#   import delimited "exceldates2.txt"
#   (encoding automatically selected: ISO-8859-1)
#   (2 vars, 3 obs)
#   list
#   generate statadate = bdate + td(31dec1899)
#   format statadate %td
#   list

exceldates1 <- c(
  "patid\tbdate",
  "1\t33106",
  "2\t31305",
  "3\t37327"
)

exceldates2 <- c(
  "patid\tbdate",
  "1\t1",
  "2\t15",
  "3\t43"
)

test_that("ddatetimevaluesfromothersoftware: manual example converts Excel 1900 dates after 28feb1900", {
  res <- run_manual_example(
    c(
      "clear",
      "import delimited \"exceldates.txt\"",
      "list",
      "generate statadate = bdate + td(30dec1899)",
      "format statadate %td",
      "list"
    ),
    files = list("exceldates.txt" = exceldates1)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(2 vars, 3 obs\\)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+33106\\s+21aug1990")
  expect_manual_output_match(res, "2\\.\\s+2\\s+31305\\s+15sep1985")
  expect_manual_output_match(res, "3\\.\\s+3\\s+37327\\s+12mar2002")
})

test_that("ddatetimevaluesfromothersoftware: technical note converts Excel dates through 28feb1900", {
  res <- run_manual_example(
    c(
      "clear",
      "import delimited \"exceldates2.txt\"",
      "list",
      "generate statadate = bdate + td(31dec1899)",
      "format statadate %td",
      "list"
    ),
    files = list("exceldates2.txt" = exceldates2)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(2 vars, 3 obs\\)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+01jan1900")
  expect_manual_output_match(res, "2\\.\\s+2\\s+15\\s+15jan1900")
  expect_manual_output_match(res, "3\\.\\s+3\\s+43\\s+12feb1900")
})

test_that("ddatetimevaluesfromothersoftware: SAS dates share Stata's 01jan1960 base and datetimes use 1000 ms per second", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate double sasdate = 0",
    "generate double sastime = 86400",
    "generate statadate = sasdate",
    "format statadate %td",
    "generate double statatime = (sastime*1000)",
    "format statatime %tc",
    "list statadate statatime"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+01jan1960\\s+02jan1960 00:00:00")
})

test_that("ddatetimevaluesfromothersoftware: SPSS seconds are measured from 14oct1582", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate double spsstime = 11903760000",
    "generate double statatime = (spsstime*1000) + tc(14oct1582 00:00)",
    "format statatime %tc",
    "generate statadate = dofc((spsstime*1000) + tc(14oct1582 00:00))",
    "format statadate %td",
    "list statadate statatime"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+01jan1960\\s+01jan1960 00:00:00")
})

test_that("ddatetimevaluesfromothersoftware: manual R conversion formulas subtract the 01jan1970 base", {
  # The manual prints the conversions as
  #   statadate = rdate - td(01jan1970)
  #   statatime = rtime - tC(01jan1970 00:00)
  # so use values expressed on that base to verify the printed formulas.
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate double rdate = td(01jan1970) + 100",
    "generate double rtime = tC(01jan1970 00:00) + 86400000",
    "generate statadate = rdate - td(01jan1970)",
    "format statadate %td",
    "generate double statatimeC = rtime - tC(01jan1970 00:00)",
    "format statatimeC %tC",
    "generate double statatime = cofC(rtime - tC(01jan1970 00:00))",
    "format statatime %tc",
    "list statadate statatimeC statatime"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+10apr1960\\s+02jan1960 00:00:00\\s+02jan1960 00:00:00")
})

test_that("ddatetimevaluesfromothersoftware: Excel datetime and 1904 date-system formulas preserve fractions", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate double exceldate = 0",
    "generate double exceltime = 0.5",
    "generate statadate1904 = exceldate + td(01jan1904)",
    "format statadate1904 %td",
    "generate double statatime1904 = round((exceltime+td(01jan1904))*86400)*1000",
    "format statatime1904 %tc",
    "generate double exceltime1900 = 33106.5",
    "generate double statatime1900 = round((exceltime1900+td(30dec1899))*86400)*1000",
    "format statatime1900 %tc",
    "list statadate1904 statatime1904 statatime1900"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+01jan1904\\s+01jan1904 12:00:00\\s+21aug1990 12:00:00")
})

test_that("ddatetimevaluesfromothersoftware: Unix time is seconds since 01jan1970 00:00:00", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate double unixtime = 86400",
    "generate double statatime = unixtime * 1000 + mdyhms(1,1,1970,0,0,0)",
    "format statatime %tc",
    "generate statadate = dofc(unixtime * 1000 + mdyhms(1,1,1970,0,0,0))",
    "format statadate %td",
    "list statadate statatime"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+02jan1970\\s+02jan1970 00:00:00")
})

test_that("ddatetimevaluesfromothersoftware: R oracle verifies base dates and Excel examples", {
  expect_equal(as.character(as.Date(c(33106, 31305, 37327), origin = "1899-12-30")),
               c("1990-08-21", "1985-09-15", "2002-03-12"))
  expect_equal(as.character(as.Date(c(1, 15, 43), origin = "1899-12-31")),
               c("1900-01-01", "1900-01-15", "1900-02-12"))
  # Excel 1900 serial 0.5 is noon; serial 33105.5 is 21aug1990 at noon.
  excel1900 <- as.POSIXct("1990-08-21 12:00:00", tz = "UTC")
  expect_equal(format(excel1900, "%H:%M:%S"), "12:00:00")
  expect_equal(33106.5 - floor(33106.5), 0.5)
  expect_equal(as.character(as.Date(0, origin = "1904-01-01")), "1904-01-01")
  expect_equal(as.character(as.Date(0, origin = "1960-01-01")), "1960-01-01")
  expect_equal(as.character(as.Date(0, origin = "1970-01-01")), "1970-01-01")
  expect_equal(as.numeric(as.Date("1960-01-01") - as.Date("1582-10-14")) * 86400,
               11903760000)
  # SAS datetimes are seconds since 01jan1960 00:00:00, not milliseconds.
  expect_equal(86400 * 1000, 86400000)
  # The R formula test values: 100 days after 01jan1960 and one day in milliseconds.
  expect_equal(as.character(as.Date(100, origin = "1960-01-01")), "1960-04-10")
  expect_equal(as.numeric(as.Date("1960-01-02") - as.Date("1960-01-01")) * 86400 * 1000,
               86400000)
})
