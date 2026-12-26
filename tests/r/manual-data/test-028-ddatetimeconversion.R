# Stata 19 Data Management Reference Manual — Datetime conversion
# https://www.stata.com/manuals/ddatetimeconversion.pdf
#
# Conversion examples from the entry:
#   clock("01dec2006 14:22", "DMYhm")
#   clock("December 1, 2006 14:22", "MDYhm")
#   clock("01-12-06 14:22", "DMYhm", 2020)
#   clock("2006-12-01", "YMD")
#   clock("14:22", "hm")
#   clock("11-2006", "MY")
#   display %d date("20060125", "YMD")
#   display %td date("060125", "20YMD")
#   display %tc clock("20060125110215", "YMDhms")
#   display %tm monthly("2020m1", "YM")
#   display %tq quarterly("2020q2", "YQ")

test_that("ddatetimeconversion: manual conversion and display examples", {
  res <- run_manual_example(
    c(
      "display %tc clock(\"01dec2006 14:22\", \"DMYhm\")",
      "display %tc clock(\"December 1, 2006 14:22\", \"MDYhm\")",
      "display %tc clock(\"01-12-06 14:22\", \"DMYhm\", 2020)",
      "display %tc clock(\"15-06-98 11:01\", \"DMYhm\", 2020)",
      "display %tc clock(\"2006-12-01\", \"YMD\")",
      "display %tc clock(\"14:22\", \"hm\")",
      "display %tc clock(\"11-2006\", \"MY\")",
      "display %d date(\"20060125\", \"YMD\")",
      "display %td date(\"060125\", \"20YMD\")",
      "display %tc clock(\"20060125110215\", \"YMDhms\")",
      "display %tm monthly(\"2020m1\", \"YM\")",
      "display %tq quarterly(\"2020q2\", \"YQ\")"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "01dec2006 14:22(:00)?")
  expect_manual_output_match(res, "15jun1998 11:01(:00)?")
  expect_manual_output_match(res, "01dec2006 00:00:00")
  expect_manual_output_match(res, "01jan1960 14:22:00")
  expect_manual_output_match(res, "01nov2006 00:00:00")
  expect_manual_output_match(res, "25jan2006\\s*$")
  expect_manual_output_match(res, "25jan2006 11:02:15")
  expect_manual_output_match(res, "2020m1")
  expect_manual_output_match(res, "2020q2")
})

test_that("ddatetimeconversion: R oracle verifies the parsed calendar dates", {
  expect_equal(as.Date("2006-12-01"), as.Date("01dec2006", format = "%d%b%Y"))
  expect_equal(as.Date("2006-01-25"), as.Date("20060125", format = "%Y%m%d"))
  expect_equal(as.Date("2006-01-25"), as.Date("060125", format = "%y%m%d"))
  fmt <- function(x) tolower(format(x, "%d%b%Y %H:%M"))
  expect_equal(fmt(as.POSIXct("2006-12-01 14:22", tz = "UTC")),
               "01dec2006 14:22")
  # topyear = 2020: 06 -> 2006, 98 -> 1998
  expect_equal(fmt(as.POSIXct("1998-06-15 11:01", tz = "UTC")),
               "15jun1998 11:01")
  expect_equal(as.Date("1998-06-15"), as.Date("15-06-98", format = "%d-%m-%y"))
  expect_equal(as.Date("1960-01-01") + 0, as.Date("1960-01-01"))
})
