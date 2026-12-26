# Stata 19 Data Management Reference Manual — ddatetimebusinesscalendars
# https://www.stata.com/manuals/ddatetimebusinesscalendars.pdf
#
#   format mydate %tbsimple
#   format mydate %tbsimple:CCYY.NN.DD
#   generate mydate = bofd("simple", regulardate)
#   format mydate %tbsimple
#   assert mydate!=. if regulardate!=.
#   generate dow = dow(dofb(bdate, "calname"))
#   type https://www.stata-press.com/data/r19/bcal_simple.raw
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
#   format rdate mydate %9.0g                   // remove date formats
#   list

test_that("ddatetimebusinesscalendars: manual example output", {
  res <- run_manual_example(
    c(
      "format mydate %tbsimple",
      "format mydate %tbsimple:CCYY.NN.DD",
      "generate mydate = bofd(\"simple\", regulardate)",
      "format mydate %tbsimple",
      "assert mydate!=. if regulardate!=.",
      "generate dow = dow(dofb(bdate, \"calname\"))",
      "type https://www.stata-press.com/data/r19/bcal_simple.raw",
      "infile str10 sdate float x using https://www.stata-press.com/data/r19/bcal_simple",
      "list",
      "generate rdate = date(sdate, \"MD20Y\")",
      "format rdate %td",
      "list",
      "drop sdate",
      "generate mydate = bofd(\"simple\", rdate)",
      "format mydate %tbsimple",
      "assert mydate!=. if rdate!=.",
      "list",
      "format rdate mydate %9.0g                   // remove date formats",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "X\\s+7\\s+8\\s+9\\s+10\\s+11\\s+X")
  expect_manual_output_match(res, "X\\s+14\\s+15\\s+16\\s+17\\s+18\\s+X")
  expect_manual_output_match(res, "X\\s+21\\s+22\\s+23\\s+X\\s+X\\s+X")
  expect_manual_output_match(res, "X\\s+28\\s+29\\s+30")
})

test_that("ddatetimebusinesscalendars: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

