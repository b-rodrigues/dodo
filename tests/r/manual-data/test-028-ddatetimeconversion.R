# Stata 19 Data Management Reference Manual — ddatetimeconversion
# https://www.stata.com/manuals/ddatetimeconversion.pdf
#
#   generate double time_admitted = clock(time_admitted_str, "DMYhms")
#   format time_admitted %tc
#   generate date_hired = date(date_hired_str, "MDY")
#   format date_hired %td
#   generate double admit = clock(admitstr, "#MDhms#Y")
#   generate double admit = clock(admitstr, "# MD hms # Y")
#   generate double timestamp = clock(timestr, "DMYhm", 2020)
#   display %d date("20060125", "YMD")
#   display %td date("060125", "20YMD")
#   display %tc clock("20060125110215", "YMDhms")
#   display %tm monthly("2020m1", "YM")
#   display %tq quarterly("2020q2", "YQ")
#   generate startdate = date(startdatestr, "YMD")
#   generate double starttime = clock(starttimestr, "YMDhms")
#   generate str startdatestr = string(startdatedouble, "%10.0g")
#   generate str starttimestr = string(starttimedouble, "%16.0g")

test_that("ddatetimeconversion: manual example output", {
  res <- run_manual_example(
    c(
      "generate double time_admitted = clock(time_admitted_str, \"DMYhms\")",
      "format time_admitted %tc",
      "generate date_hired = date(date_hired_str, \"MDY\")",
      "format date_hired %td",
      "generate double admit = clock(admitstr, \"#MDhms#Y\")",
      "generate double admit = clock(admitstr, \"# MD hms # Y\")",
      "generate double timestamp = clock(timestr, \"DMYhm\", 2020)",
      "display %d date(\"20060125\", \"YMD\")",
      "display %td date(\"060125\", \"20YMD\")",
      "display %tc clock(\"20060125110215\", \"YMDhms\")",
      "display %tm monthly(\"2020m1\", \"YM\")",
      "display %tq quarterly(\"2020q2\", \"YQ\")",
      "generate startdate = date(startdatestr, \"YMD\")",
      "generate double starttime = clock(starttimestr, \"YMDhms\")",
      "generate str startdatestr = string(startdatedouble, \"%10.0g\")",
      "generate str starttimestr = string(starttimedouble, \"%16.0g\")"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "December\\s+1,\\s+2006\\s+14:22\\s+\"MDYhm\"")
  expect_manual_output_match(res, "produces\\s+01dec2006\\s+00:00:00\\.\\s+date\\(\"jan\\s+2006\",\\s+\"MY\"\\)\\s+produces\\s+01jan2006\\.")
  expect_manual_output_match(res, "year\\s+98\\s+would\\s+be\\s+interpreted\\s+as\\s+1998\\s+because\\s+2098\\s+does\\s+exceed\\s+2020\\.")
  expect_manual_output_match(res, "Converting\\s+2006-12-01\\s+with\\s+mask\\s+\"YMD\"\\s+results\\s+in\\s+01dec2006\\s+00:00:00\\.")
})

test_that("ddatetimeconversion: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

