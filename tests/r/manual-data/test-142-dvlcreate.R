# Stata 19 Data Management Reference Manual — vl create
# https://www.stata.com/manuals/dvlcreate.pdf
#
# Remarks examples:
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

dvlcreate_setup <- c(
  "clear",
  "set obs 5",
  "forvalues i = 1/100 {",
  "        generate x`i' = `i'",
  "}",
  "generate w1 = 1",
  "generate w2 = 2",
  "generate w3 = 3",
  "generate y = 4"
)

test_that("dvlcreate: manual example creates, modifies, labels, and drops lists", {
  res <- run_manual_example(c(
    dvlcreate_setup,
    "vl create myxvars = (x1-x100)",
    "vl create othervars = (w1 w2 w3)",
    "vl create indepvars = myxvars",
    "display \"L1=\" \"$indepvars\"",
    "vl modify indepvars = myxvars + othervars",
    "display \"LPLUS=\" \"$indepvars\"",
    "vl modify indepvars = myxvars - othervars",
    "display \"LMINUS=\" \"$indepvars\"",
    "vl modify indepvars = myxvars + (w1 w2 w3)",
    "vl label indepvars \"My brilliant choice of variables\"",
    "display \"L2=\" \"$indepvars\"",
    "vl dir",
    "vl list indepvars",
    "vl drop indepvars",
    "display \"AFTER=\" \"$indepvars\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: \\$myxvars initialized with 100 variables\\.")
  expect_manual_output_match(res, "note: \\$othervars initialized with 3 variables\\.")
  expect_manual_output_match(res, "note: \\$indepvars initialized with 100 variables\\.")
  tag1 <- manual_tag(res, "L1")
  expect_equal(length(strsplit(tag1, "\\s+")[[1]]), 100L)
  expect_false(grepl("w1", tag1))
  tag_plus <- manual_tag(res, "LPLUS")
  expect_equal(length(strsplit(tag_plus, "\\s+")[[1]]), 103L)
  expect_match(tag_plus, "x100 w1 w2 w3$")
  tag_minus <- manual_tag(res, "LMINUS")
  # Variables in othervars that are not in myxvars are ignored by the difference.
  expect_equal(tag_minus, tag1)
  tag2 <- manual_tag(res, "L2")
  expect_match(tag2, "^x1 x2 ")
  expect_match(tag2, "x100 w1 w2 w3$")
  expect_equal(length(strsplit(tag2, "\\s+")[[1]]), 103L)
  expect_manual_output_match(res, "My brilliant choice of variables")
  tag_after <- manual_tag(res, "AFTER")
  expect_equal(tag_after, "")
})

test_that("dvlcreate: manual example substitutes interactions with variable lists", {
  res <- run_manual_example(c(
    "clear",
    "set obs 5",
    "generate y = 4",
    "generate gender = 1",
    "generate x = 10",
    "generate x1 = 1",
    "generate x2 = 2",
    "generate x100 = 100",
    "vl create myfactors = (gender)",
    "vl create mycontinuous = (x1 x2)",
    "vl substitute myinteractions = i.myfactors##c.mycontinuous",
    "display \"MI1=\" \"$myinteractions\"",
    "vl substitute myinteractions = i.gender##c.(mycontinuous x100)",
    "display \"MI2=\" \"$myinteractions\"",
    "vl create x = (x1 x2)",
    "vl substitute myinteractions = i.gender##c.(mycontinuous x)",
    "display \"MI3=\" \"$myinteractions\"",
    "vl drop myinteractions",
    "vl substitute myinteractions = i.myfactors##c.mycontinuous",
    "display \"MI4=\" \"$myinteractions\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  mi1 <- manual_tag(res, "MI1")
  expect_match(mi1, "i\\.gender")
  expect_match(mi1, "x1")
  expect_match(mi1, "x2")
  expect_match(mi1, "i\\.gender#c\\.x1")
  mi2 <- manual_tag(res, "MI2")
  expect_match(mi2, "i\\.gender##c\\.\\(mycontinuous x100\\)|i\\.gender|#c\\.x100")
  expect_match(mi2, "x100")
  expect_match(mi2, "#c\\.x100")
  mi3 <- manual_tag(res, "MI3")
  # x is both a variable and, after vl create x, a variable list; vl
  # substitute prefers the variable list and therefore expands x1 and x2.
  expect_match(mi3, "i\\.gender#c\\.x1")
  expect_match(mi3, "i\\.gender#c\\.x2")
  expect_equal(manual_tag(res, "MI4"), mi1)
})

test_that("dvlcreate: manual example uses lists with summarize and regress", {
  res <- run_manual_example(c(
    dvlcreate_setup,
    "vl create myxvars = (x1-x100)",
    "vl create indepvars = myxvars",
    "vl modify indepvars = myxvars + (w1 w2 w3)",
    "summarize $indepvars",
    "regress y $indepvars",
    "vl rebuild"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\. dev\\.?\\s+Min\\s+Max")
  expect_manual_output_match(res, "w1\\s+5\\s+1\\s+0\\s+1\\s+1")
  expect_manual_output_match(res, "w2\\s+5\\s+2\\s+0\\s+2\\s+2")
  expect_manual_output_match(res, "w3\\s+5\\s+3\\s+0\\s+3\\s+3")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+5")
})
