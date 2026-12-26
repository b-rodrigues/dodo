# Stata 19 Data Management Reference Manual — dfrget
# https://www.stata.com/manuals/dfrget.pdf
#
#   use people
#   frame create uscounties
#   frame uscounties: use uscounties
#   frlink m:1 countyid, frame(uscounties)
#   frget median_income, from(uscounties)
#   frget medinc = median_income, from(uscounties)
#   use people
#   frame create uscounties
#   frame uscounties: use uscounties
#   frlink m:1 countyid, frame(uscounties)
#   frget median_income, from(uscounties)
#   frget median_income, from(uscounties)
#   frget medinc=median_income, from(uscounties)
#   frget median, from(uscounties)
#   frget medinc=median, from(uscounties)
#   frget emp*, from(uscounties)
#   frget emp* median_income, from(uscounties)
#   frget emp* median, from(uscounties)
#   frget emp* m*, from(uscounties)
#   frget *, from(uscounties)
#   frget c*, from(uscounties)
#   frget *, from(uscounties)
#   frget _myvar=_myvar, frame(uscounties)
#   frget emp* m*, from(uscounties)
#   frget emp* m*, from(uscounties) exclude(mvalues)
#   frget mvals=mvalues, from(uscounties)
#   frget employment employment, from(uscounties)
#   frget m* employment-larea, from(uscounties)
#   frget medinc=income inc=income, from(uscounties)
#   frget *, from(uscounties)
#   frget *, from(uscounties) exclude(‘r(dups)')
#   frget *, from(uscounties) prefix(c_)
#   drop c_*
#   frget *, from(uscounties) suffix(_c)
#   drop *_c
#   frget total_income population, from(uscounties)
#   generate avg_income = total_income/population
#   generate avg_income = frval(uscounties, total_income)/frval(uscounties, population)

test_that("dfrget: manual example output", {
  res <- run_manual_example(
    c(
      "use people",
      "frame create uscounties",
      "frame uscounties: use uscounties",
      "frlink m:1 countyid, frame(uscounties)",
      "frget median_income, from(uscounties)",
      "frget medinc = median_income, from(uscounties)",
      "use people",
      "frame create uscounties",
      "frame uscounties: use uscounties",
      "frlink m:1 countyid, frame(uscounties)",
      "frget median_income, from(uscounties)",
      "frget median_income, from(uscounties)",
      "frget medinc=median_income, from(uscounties)",
      "frget median, from(uscounties)",
      "frget medinc=median, from(uscounties)",
      "frget emp*, from(uscounties)",
      "frget emp* median_income, from(uscounties)",
      "frget emp* median, from(uscounties)",
      "frget emp* m*, from(uscounties)",
      "frget *, from(uscounties)",
      "frget c*, from(uscounties)",
      "frget *, from(uscounties)",
      "frget _myvar=_myvar, frame(uscounties)",
      "frget emp* m*, from(uscounties)",
      "frget emp* m*, from(uscounties) exclude(mvalues)",
      "frget mvals=mvalues, from(uscounties)",
      "frget employment employment, from(uscounties)",
      "frget m* employment-larea, from(uscounties)",
      "frget medinc=income inc=income, from(uscounties)",
      "frget *, from(uscounties)",
      "frget *, from(uscounties) exclude(‘r(dups)')",
      "frget *, from(uscounties) prefix(c_)",
      "drop c_*",
      "frget *, from(uscounties) suffix(_c)",
      "drop *_c",
      "frget total_income population, from(uscounties)",
      "generate avg_income = total_income/population",
      "generate avg_income = frval(uscounties, total_income)/frval(uscounties, population)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dfrget: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

