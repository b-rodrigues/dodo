# Stata 19 Data Management Reference Manual — Datetime relative dates
# https://www.stata.com/manuals/ddatetimerelativedates.pdf
#
# Example 1: Birthdays in other years
#   use https://www.stata-press.com/data/r19/birthdays
#   (Fictional data for calculating birthdays)
#   list, sepby(dob)
#   generate bday = birthday(dob, year)
#   format bday %tdDay_DD_Mon_CCYY
#   list dob year bday, sepby(dob)
#   generate abday = birthday(dob, year, "28feb")
#   format abday %tdDay_DD_Mon_CCYY
#   list dob year abday, sepby(dob)
#   generate nbday = nextbirthday(dob, date)
#   format nbday %tdDay_DD_Mon_CCYY
#   list dob date nbday, sepby(dob)
#   generate anbday = nextbirthday(dob, date, "28feb")
#   format anbday %tdDay_DD_Mon_CCYY
#   list dob date anbday, sepby(dob)
#
# Literal examples in Remarks and examples:
#   display daysinmonth(mdy(2,15,2020))
#   display %td firstdayofmonth(mdy(2,15,2020))
#   display %td lastdayofmonth(mdy(2,15,2020))
#   display isleapyear(2020) / isleapyear(2021) / isleapyear(2100) / isleapyear(2400)
#   display previousleapyear(2023) / nextleapyear(2023) / previousleapyear(2024) / nextleapyear(2024)
#   display isleapsecond(tC(30jun1972 23:59:59.999))
#   display isleapsecond(tC(30jun1972 23:59:60.000))
#   display isleapsecond(tC(30jun1972 23:59:60.999))
#   display isleapsecond(tC(01jul1972 00:00:0))
#   display %tc cofC(tC(31dec2016 23:59:60))
#   display %td firstweekdayofmonth(1, 2000, "Monday")

test_that("ddatetimerelativedates: manual example 1 computes birthdays for leaplings and nonleaplings", {
  res <- run_manual_example(
    c(
      "use \"birthdays.dta\"",
      "list, sepby(dob)",
      "generate bday = birthday(dob, year)",
      "format bday %tdDay_DD_Mon_CCYY",
      "list dob year bday, sepby(dob)",
      "generate abday = birthday(dob, year, \"28feb\")",
      "format abday %tdDay_DD_Mon_CCYY",
      "list dob year abday, sepby(dob)",
      "generate nbday = nextbirthday(dob, date)",
      "format nbday %tdDay_DD_Mon_CCYY",
      "list dob date nbday, sepby(dob)",
      "generate anbday = nextbirthday(dob, date, \"28feb\")",
      "format anbday %tdDay_DD_Mon_CCYY",
      "list dob date anbday, sepby(dob)"
    ),
    data = c("birthdays")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Fictional data for calculating birthdays\\)")

  # Initial data listing.
  expect_manual_output_match(res, "1\\.\\s+Mon 28 Aug 1967\\s+Thu 27 Aug 2020\\s+2020")
  expect_manual_output_match(res, "2\\.\\s+Mon 28 Aug 1967\\s+Sat 28 Aug 2021\\s+2021")
  expect_manual_output_match(res, "3\\.\\s+Mon 28 Aug 1967\\s+Mon 29 Aug 2022\\s+2022")
  expect_manual_output_match(res, "4\\.\\s+Thu 29 Feb 1968\\s+Tue 28 Feb 2023\\s+2023")
  expect_manual_output_match(res, "5\\.\\s+Thu 29 Feb 1968\\s+Thu 29 Feb 2024\\s+2024")
  expect_manual_output_match(res, "6\\.\\s+Thu 29 Feb 1968\\s+Sat 01 Mar 2025\\s+2025")

  # birthday(dob, year): default nonleap birthday is 01mar.
  expect_manual_output_match(res, "1\\.\\s+Mon 28 Aug 1967\\s+2020\\s+Fri 28 Aug 2020")
  expect_manual_output_match(res, "2\\.\\s+Mon 28 Aug 1967\\s+2021\\s+Sat 28 Aug 2021")
  expect_manual_output_match(res, "3\\.\\s+Mon 28 Aug 1967\\s+2022\\s+Sun 28 Aug 2022")
  expect_manual_output_match(res, "4\\.\\s+Thu 29 Feb 1968\\s+2023\\s+Wed 01 Mar 2023")
  expect_manual_output_match(res, "5\\.\\s+Thu 29 Feb 1968\\s+2024\\s+Thu 29 Feb 2024")
  expect_manual_output_match(res, "6\\.\\s+Thu 29 Feb 1968\\s+2025\\s+Sat 01 Mar 2025")

  # birthday(dob, year, "28feb") for leaplings.
  expect_manual_output_match(res, "4\\.\\s+Thu 29 Feb 1968\\s+2023\\s+Tue 28 Feb 2023")
  expect_manual_output_match(res, "5\\.\\s+Thu 29 Feb 1968\\s+2024\\s+Thu 29 Feb 2024")
  expect_manual_output_match(res, "6\\.\\s+Thu 29 Feb 1968\\s+2025\\s+Fri 28 Feb 2025")

  # nextbirthday(dob, date): strictly after date, default leapling birthday 01mar.
  expect_manual_output_match(res, "1\\.\\s+Mon 28 Aug 1967\\s+Thu 27 Aug 2020\\s+Fri 28 Aug 2020")
  expect_manual_output_match(res, "2\\.\\s+Mon 28 Aug 1967\\s+Sat 28 Aug 2021\\s+Sun 28 Aug 2022")
  expect_manual_output_match(res, "3\\.\\s+Mon 28 Aug 1967\\s+Mon 29 Aug 2022\\s+Mon 28 Aug 2023")
  expect_manual_output_match(res, "4\\.\\s+Thu 29 Feb 1968\\s+Tue 28 Feb 2023\\s+Wed 01 Mar 2023")
  expect_manual_output_match(res, "5\\.\\s+Thu 29 Feb 1968\\s+Thu 29 Feb 2024\\s+Sat 01 Mar 2025")
  expect_manual_output_match(res, "6\\.\\s+Thu 29 Feb 1968\\s+Sat 01 Mar 2025\\s+Sun 01 Mar 2026")

  # nextbirthday(dob, date, "28feb") for leaplings.
  expect_manual_output_match(res, "4\\.\\s+Thu 29 Feb 1968\\s+Tue 28 Feb 2023\\s+Thu 29 Feb 2024")
  expect_manual_output_match(res, "5\\.\\s+Thu 29 Feb 1968\\s+Thu 29 Feb 2024\\s+Fri 28 Feb 2025")
  expect_manual_output_match(res, "6\\.\\s+Thu 29 Feb 1968\\s+Sat 01 Mar 2025\\s+Sat 28 Feb 2026")
})

test_that("ddatetimerelativedates: manual literal examples for months, leap years, leap seconds, and weekdays", {
  res <- run_manual_example(c(
    "display \"DIM=\" daysinmonth(mdy(2,15,2020))",
    "display %td firstdayofmonth(mdy(2,15,2020))",
    "display %td lastdayofmonth(mdy(2,15,2020))",
    "display \"LY2020=\" isleapyear(2020)",
    "display \"LY2021=\" isleapyear(2021)",
    "display \"LY2100=\" isleapyear(2100)",
    "display \"LY2400=\" isleapyear(2400)",
    "display \"PREV2023=\" previousleapyear(2023)",
    "display \"NEXT2023=\" nextleapyear(2023)",
    "display \"PREV2024=\" previousleapyear(2024)",
    "display \"NEXT2024=\" nextleapyear(2024)",
    "display \"LS_PRE=\" isleapsecond(tC(30jun1972 23:59:59.999))",
    "display \"LS_START=\" isleapsecond(tC(30jun1972 23:59:60.000))",
    "display \"LS_END=\" isleapsecond(tC(30jun1972 23:59:60.999))",
    "display \"LS_POST=\" isleapsecond(tC(01jul1972 00:00:0))",
    "display %tc cofC(tC(31dec2016 23:59:60))",
    "display %td firstweekdayofmonth(1, 2000, \"Monday\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "DIM"), 29)
  expect_manual_output_match(res, "^\\s*01feb2020\\s*$")
  expect_manual_output_match(res, "^\\s*29feb2020\\s*$")
  expect_identical(manual_num(res, "LY2020"), 1)
  expect_identical(manual_num(res, "LY2021"), 0)
  expect_identical(manual_num(res, "LY2100"), 0)
  expect_identical(manual_num(res, "LY2400"), 1)
  expect_identical(manual_num(res, "PREV2023"), 2020)
  expect_identical(manual_num(res, "NEXT2023"), 2024)
  expect_identical(manual_num(res, "PREV2024"), 2020)
  expect_identical(manual_num(res, "NEXT2024"), 2028)
  expect_identical(manual_num(res, "LS_PRE"), 0)
  expect_identical(manual_num(res, "LS_START"), 1)
  expect_identical(manual_num(res, "LS_END"), 1)
  expect_identical(manual_num(res, "LS_POST"), 0)
  expect_manual_output_match(res, "^\\s*01jan2017 00:00:00\\s*$")
  expect_manual_output_match(res, "^\\s*03jan2000\\s*$")
})

test_that("ddatetimerelativedates: R oracle validates birthdays and leap-year rules", {
  raw <- haven::read_dta(manual_data_path("birthdays"))
  expect_equal(dim(raw), c(6L, 3L))
  expect_equal(names(raw), c("dob", "date", "year"))
  expect_equal(attr(raw, "label"), "Fictional data for calculating birthdays")
  expect_equal(attr(raw$dob, "label"), "Date of birth")
  expect_equal(attr(raw$dob, "format.stata"), "%tdDay_DD_Mon_CCYY")
  expect_equal(attr(raw$date, "label"), "Date")
  expect_equal(attr(raw$year, "label"), "Year")

  dob <- as.Date(as.numeric(raw$dob), origin = "1970-01-01")
  date <- as.Date(as.numeric(raw$date), origin = "1970-01-01")
  year <- as.integer(raw$year)
  expect_equal(dob, as.Date(c("1967-08-28", "1967-08-28", "1967-08-28",
                              "1968-02-29", "1968-02-29", "1968-02-29")))
  expect_equal(date, as.Date(c("2020-08-27", "2021-08-28", "2022-08-29",
                               "2023-02-28", "2024-02-29", "2025-03-01")))
  expect_equal(year, 2020:2025)

  birthday_in <- function(d, y, snl = "01mar") {
    m <- as.integer(format(d, "%m"))
    day <- as.integer(format(d, "%d"))
    leap <- (y %% 4L == 0L & y %% 100L != 0L) | y %% 400L == 0L
    feb29_nonleap <- m == 2L & day == 29L & !leap
    if (any(feb29_nonleap)) {
      if (identical(snl, "28feb")) {
        day[feb29_nonleap] <- 28L
      } else {
        m[feb29_nonleap] <- 3L
        day[feb29_nonleap] <- 1L
      }
    }
    as.Date(sprintf("%04d-%02d-%02d", y, m, day), format = "%Y-%m-%d")
  }

  nextbirthday_in <- function(d, after, snl = "01mar") {
    y <- as.integer(format(after, "%Y"))
    out <- birthday_in(d, y, snl)
    earlier <- out <= after
    if (any(earlier)) {
      out[earlier] <- birthday_in(d[earlier], y[earlier] + 1L, snl)
    }
    out
  }

  bday <- birthday_in(dob, year)
  abday <- birthday_in(dob, year, "28feb")
  nbday <- nextbirthday_in(dob, date)
  anbday <- nextbirthday_in(dob, date, "28feb")
  expect_equal(bday, as.Date(c("2020-08-28", "2021-08-28", "2022-08-28",
                               "2023-03-01", "2024-02-29", "2025-03-01")))
  expect_equal(abday, as.Date(c("2020-08-28", "2021-08-28", "2022-08-28",
                                "2023-02-28", "2024-02-29", "2025-02-28")))
  expect_equal(nbday, as.Date(c("2020-08-28", "2022-08-28", "2023-08-28",
                                "2023-03-01", "2025-03-01", "2026-03-01")))
  expect_equal(anbday, as.Date(c("2020-08-28", "2022-08-28", "2023-08-28",
                                 "2024-02-29", "2025-02-28", "2026-02-28")))
  expect_true(all(abday[4:6] <= bday[4:6]))
  expect_true(all(abday[c(4, 6)] < bday[c(4, 6)]))
  expect_true(all(nbday > date))
})
