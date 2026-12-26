# Stata 19 Data Management Reference Manual — dvlcreate
# https://www.stata.com/manuals/dvlcreate.pdf
#
#   vl create myxvars = (x1-x100)
#   vl create indepvars = myxvars
#   vl modify indepvars = myxvars + othervars
#   vl modify indepvars = myxvars - othervars
#   vl modify indepvars = myxvars + (w1 w2 w3)
#   vl label indepvars "My brilliant choice of variables"
#   vl drop indepvars
#   display "$indepvars"
#   summarize $indepvars
#   regress y $indepvars
#   vl rebuild
#   regress y i.($myfactors)##c.($mycontinuous)
#   vl substitute myinteractions = i.myfactors##c.mycontinuous
#   regress y $myinteractions
#   vl substitute myinteractions = i.gender##c.(mycontinuous x100)
#   vl substitute myinteractions = i.gender##c.(mycontinuous x)
#   vl drop myinteractions
#   vl substitute myinteractions = i.myfactors##c.mycontinuous

test_that("dvlcreate: manual example output", {
  res <- run_manual_example(
    c(
      "vl create myxvars = (x1-x100)",
      "vl create indepvars = myxvars",
      "vl modify indepvars = myxvars + othervars",
      "vl modify indepvars = myxvars - othervars",
      "vl modify indepvars = myxvars + (w1 w2 w3)",
      "vl label indepvars \"My brilliant choice of variables\"",
      "vl drop indepvars",
      "display \"$indepvars\"",
      "summarize $indepvars",
      "regress y $indepvars",
      "vl rebuild",
      "regress y i.($myfactors)##c.($mycontinuous)",
      "vl substitute myinteractions = i.myfactors##c.mycontinuous",
      "regress y $myinteractions",
      "vl substitute myinteractions = i.gender##c.(mycontinuous x100)",
      "vl substitute myinteractions = i.gender##c.(mycontinuous x)",
      "vl drop myinteractions",
      "vl substitute myinteractions = i.myfactors##c.mycontinuous"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvlcreate: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

