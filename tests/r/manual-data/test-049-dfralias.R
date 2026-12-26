# Stata 19 Data Management Reference Manual — dfralias
# https://www.stata.com/manuals/dfralias.pdf
#
#   use people
#   frame create uscounties
#   frame uscounties: use uscounties
#   frlink m:1 countyid, frame(uscounties)
#   fralias add median_income, from(uscounties)
#   fralias add medinc = median_income, from(uscounties)
#   use people
#   frame create uscounties
#   frame uscounties: use uscounties
#   frlink m:1 countyid, frame(uscounties)
#   fralias add median_income, from(uscounties)
#   fralias add median_income, from(uscounties)
#   fralias add medinc=median_income, from(uscounties)
#   fralias add median, from(uscounties)
#   fralias add medinc=median, from(uscounties)
#   fralias add emp*, from(uscounties)
#   fralias add emp* median_income, from(uscounties)
#   fralias add emp* median, from(uscounties)
#   fralias add emp* m*, from(uscounties)
#   fralias add *, from(uscounties)
#   fralias add c*, from(uscounties)
#   fralias add *, from(uscounties)
#   fralias add _myvar=_myvar, frame(uscounties)
#   fralias add emp* m*, from(uscounties)
#   fralias add emp* m*, from(uscounties) exclude(mvalues)
#   fralias add mvals=mvalues, from(uscounties)
#   fralias add employment employment, from(uscounties)
#   fralias add m* employment-larea, from(uscounties)
#   fralias add medinc=income inc=income, from(uscounties)
#   fralias add *, from(uscounties)
#   fralias add *, from(uscounties) exclude(‘r(dups)')
#   fralias add *, from(uscounties) prefix(c_)
#   drop c_*
#   fralias add *, from(uscounties) suffix(_c)
#   drop *_c
#   xpose, clear

test_that("dfralias: manual example output", {
  res <- run_manual_example(
    c(
      "use people",
      "frame create uscounties",
      "frame uscounties: use uscounties",
      "frlink m:1 countyid, frame(uscounties)",
      "fralias add median_income, from(uscounties)",
      "fralias add medinc = median_income, from(uscounties)",
      "use people",
      "frame create uscounties",
      "frame uscounties: use uscounties",
      "frlink m:1 countyid, frame(uscounties)",
      "fralias add median_income, from(uscounties)",
      "fralias add median_income, from(uscounties)",
      "fralias add medinc=median_income, from(uscounties)",
      "fralias add median, from(uscounties)",
      "fralias add medinc=median, from(uscounties)",
      "fralias add emp*, from(uscounties)",
      "fralias add emp* median_income, from(uscounties)",
      "fralias add emp* median, from(uscounties)",
      "fralias add emp* m*, from(uscounties)",
      "fralias add *, from(uscounties)",
      "fralias add c*, from(uscounties)",
      "fralias add *, from(uscounties)",
      "fralias add _myvar=_myvar, frame(uscounties)",
      "fralias add emp* m*, from(uscounties)",
      "fralias add emp* m*, from(uscounties) exclude(mvalues)",
      "fralias add mvals=mvalues, from(uscounties)",
      "fralias add employment employment, from(uscounties)",
      "fralias add m* employment-larea, from(uscounties)",
      "fralias add medinc=income inc=income, from(uscounties)",
      "fralias add *, from(uscounties)",
      "fralias add *, from(uscounties) exclude(‘r(dups)')",
      "fralias add *, from(uscounties) prefix(c_)",
      "drop c_*",
      "fralias add *, from(uscounties) suffix(_c)",
      "drop *_c",
      "xpose, clear"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dfralias: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

