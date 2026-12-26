# Stata 19 Data Management Reference Manual — vl
# https://www.stata.com/manuals/dvl.pdf
#
# Example (auto dataset):
#   sysuse auto
#   vl set
#   vl list, minimum maximum observations
#   vl move vluncertain vlcontinuous
#   tabulate rep78
#   vl move (rep78) vlcontinuous
#   vl create power = (gear_ratio displacement weight)
#   vl create nonpower = (turn length rep78)
#   vl modify power = power + (length)
#   vl list (length), user
#   vl modify nonpower = nonpower - (length)
#   vl create xvars = power + nonpower
#   vl list (*)
#   vl substitute indepvars = i.vlcategorical##c.xvars
#   display "$indepvars"

test_that("dvl: manual auto example classifies variables and moves vluncertain", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set",
    "vl list, minimum maximum observations",
    "vl move vluncertain vlcontinuous",
    "tabulate rep78",
    "vl move (rep78) vlcontinuous",
    "vl create power = (gear_ratio displacement weight)",
    "vl create nonpower = (turn length rep78)",
    "vl modify power = power + (length)",
    "vl list (length), user"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\$vlcategorical\\s+2\\s+categorical variables")
  expect_manual_output_match(res, "\\$vlcontinuous\\s+2\\s+continuous variables")
  expect_manual_output_match(res, "\\$vluncertain\\s+7\\s+perhaps continuous, perhaps categorical variables")
  expect_manual_output_match(res, "\\$vlother\\s+0\\s+all missing or constant variables")
  expect_manual_output_match(res, "rep78\\s+\\$vlcategorical\\s+integers >=0\\s+5\\s+1\\s+5\\s+69")
  expect_manual_output_match(res, "foreign\\s+\\$vlcategorical\\s+0 and 1\\s+2\\s+0\\s+1\\s+74")
  expect_manual_output_match(res, "headroom\\s+\\$vlcontinuous\\s+noninteger\\s+1\\.5\\s+5\\s+74")
  expect_manual_output_match(res, "price\\s+\\$vluncertain\\s+integers >=0\\s+74\\s+3291\\s+15906\\s+74")
  expect_manual_output_match(res, "note: 7 variables specified and 7 variables moved\\.")
  expect_manual_output_match(res, "\\$vlcontinuous\\s+7")
  expect_manual_output_match(res, "\\$vluncertain\\s+-7")
  expect_manual_output_match(res, "1\\s+2\\s+2\\.90\\s+2\\.90")
  expect_manual_output_match(res, "2\\s+8\\s+11\\.59\\s+14\\.49")
  expect_manual_output_match(res, "3\\s+30\\s+43\\.48\\s+57\\.97")
  expect_manual_output_match(res, "4\\s+18\\s+26\\.09\\s+84\\.06")
  expect_manual_output_match(res, "5\\s+11\\s+15\\.94\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+69\\s+100\\.00")
  expect_manual_output_match(res, "note: 1 variable specified and 1 variable moved\\.")
  expect_manual_output_match(res, "note: \\$power initialized with 3 variables\\.")
  expect_manual_output_match(res, "note: \\$nonpower initialized with 3 variables\\.")
  expect_manual_output_match(res, "note: 1 variable added to \\$power\\.")
  expect_manual_output_match(res, "length\\s+\\$nonpower\\s+integers >=0\\s+47")
  expect_manual_output_match(res, "length\\s+\\$power\\s+integers >=0\\s+47")
})

test_that("dvl: manual auto example builds xvars and substitutes interactions", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl move vluncertain vlcontinuous",
    "vl move (rep78) vlcontinuous",
    "vl create power = (gear_ratio displacement weight)",
    "vl create nonpower = (turn length rep78)",
    "vl modify power = power + (length)",
    "vl modify nonpower = nonpower - (length)",
    "vl create xvars = power + nonpower",
    "vl substitute indepvars = i.vlcategorical##c.xvars",
    "display \"INDEP=\" \"$indepvars\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: \\$xvars initialized with 6 variables\\.")
  tag <- manual_tag(res, "INDEP")
  expect_match(tag, "^i\\.foreign gear_ratio displacement weight length turn rep78")
  expect_match(tag, "i\\.foreign#c\\.gear_ratio")
  expect_match(tag, "i\\.foreign#c\\.rep78")
  expect_false(grepl("i\\.rep78", tag))
})
