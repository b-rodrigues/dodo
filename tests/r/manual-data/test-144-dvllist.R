# Stata 19 Data Management Reference Manual — vl list
# https://www.stata.com/manuals/dvllist.pdf
#
# Example 1:
#   sysuse auto
#   vl set, nonotes
#   vl list
#   vl move vluncertain vlcontinuous
#   vl dir
#   vl create power = (gear_ratio weight displacement)
#   vl create other = (price turn length)
#   vl list, minimum maximum observations
#   vl list (*)
#   vl list (*), user
#   vl substitute indepvars = i.vlcategorical##c.(power other)
#   vl dir
#   display "$indepvars"

vl_list_setup <- c(
  "use \"auto.dta\"",
  "vl set, nonotes",
  "vl list",
  "vl move vluncertain vlcontinuous",
  "vl dir",
  "vl create power = (gear_ratio weight displacement)",
  "vl create other = (price turn length)"
)

test_that("dvllist: manual example lists system and user-defined variable lists", {
  res <- run_manual_example(c(
    vl_list_setup,
    "vl list, minimum maximum observations",
    "vl list (*)",
    "vl list (*), user"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\$vlcategorical\\s+2\\s+categorical variables")
  expect_manual_output_match(res, "\\$vlcontinuous\\s+2\\s+continuous variables")
  expect_manual_output_match(res, "\\$vluncertain\\s+7\\s+perhaps continuous, perhaps categorical variables")
  expect_manual_output_match(res, "rep78\\s+\\$vlcategorical\\s+integers >=0\\s+5")
  expect_manual_output_match(res, "foreign\\s+\\$vlcategorical\\s+0 and 1\\s+2")
  expect_manual_output_match(res, "headroom\\s+\\$vlcontinuous\\s+noninteger")
  expect_manual_output_match(res, "gear_ratio\\s+\\$vlcontinuous\\s+noninteger")
  expect_manual_output_match(res, "price\\s+\\$vluncertain\\s+integers >=0\\s+74")
  expect_manual_output_match(res, "mpg\\s+\\$vluncertain\\s+integers >=0\\s+21")
  expect_manual_output_match(res, "trunk\\s+\\$vluncertain\\s+integers >=0\\s+18")
  expect_manual_output_match(res, "weight\\s+\\$vluncertain\\s+integers >=0\\s+64")
  expect_manual_output_match(res, "length\\s+\\$vluncertain\\s+integers >=0\\s+47")
  expect_manual_output_match(res, "turn\\s+\\$vluncertain\\s+integers >=0\\s+18")
  expect_manual_output_match(res, "displacement\\s+\\$vluncertain\\s+integers >=0\\s+31")
  expect_manual_output_match(res, "note: 7 variables specified and 7 variables moved\\.")
  expect_manual_output_match(res, "\\$vlcategorical\\s+2\\s+categorical variables")
  expect_manual_output_match(res, "\\$vlcontinuous\\s+9\\s+continuous variables")
  expect_manual_output_match(res, "\\$vluncertain\\s+0\\s+perhaps continuous, perhaps categorical variables")
  expect_manual_output_match(res, "note: \\$power initialized with 3 variables\\.")
  expect_manual_output_match(res, "note: \\$other initialized with 3 variables\\.")

  expect_manual_output_match(res, "rep78\\s+\\$vlcategorical\\s+integers >=0\\s+5\\s+1\\s+5\\s+69")
  expect_manual_output_match(res, "foreign\\s+\\$vlcategorical\\s+0 and 1\\s+2\\s+0\\s+1\\s+74")
  expect_manual_output_match(res, "headroom\\s+\\$vlcontinuous\\s+noninteger\\s+1\\.5\\s+5\\s+74")
  expect_manual_output_match(res, "gear_ratio\\s+\\$vlcontinuous\\s+noninteger\\s+2\\.19\\s+3\\.89\\s+74")
  expect_manual_output_match(res, "price\\s+\\$vlcontinuous\\s+integers >=0\\s+74\\s+3291\\s+15906\\s+74")
  expect_manual_output_match(res, "mpg\\s+\\$vlcontinuous\\s+integers >=0\\s+21\\s+12\\s+41\\s+74")
  expect_manual_output_match(res, "weight\\s+\\$vlcontinuous\\s+integers >=0\\s+64\\s+1760\\s+4840\\s+74")
  expect_manual_output_match(res, "gear_ratio\\s+\\$power\\s+noninteger\\s+2\\.19\\s+3\\.89\\s+74")
  expect_manual_output_match(res, "weight\\s+\\$power\\s+integers >=0\\s+64\\s+1760\\s+4840\\s+74")
  expect_manual_output_match(res, "displacement\\s+\\$power\\s+integers >=0\\s+31\\s+79\\s+425\\s+74")
  expect_manual_output_match(res, "price\\s+\\$other\\s+integers >=0\\s+74\\s+3291\\s+15906\\s+74")
  expect_manual_output_match(res, "turn\\s+\\$other\\s+integers >=0\\s+18\\s+31\\s+51\\s+74")
  expect_manual_output_match(res, "length\\s+\\$other\\s+integers >=0\\s+47\\s+142\\s+233\\s+74")

  expect_manual_output_match(res, "price\\s+\\$vlcontinuous\\s+integers >=0\\s+74")
  expect_manual_output_match(res, "price\\s+\\$other\\s+integers >=0\\s+74")
  expect_manual_output_match(res, "mpg\\s+\\$vlcontinuous\\s+integers >=0\\s+21")
  expect_manual_output_match(res, "mpg\\s+not in vluser\\s+21")
  expect_manual_output_match(res, "rep78\\s+not in vluser\\s+5")
  expect_manual_output_match(res, "weight\\s+\\$power\\s+integers >=0\\s+64")
  expect_manual_output_match(res, "price\\s+\\$other\\s+integers >=0\\s+74")
  expect_manual_output_match(res, "mpg\\s+not in vluser\\s+21")
  expect_manual_output_match(res, "weight\\s+\\$power\\s+integers >=0\\s+64")
  expect_manual_output_match(res, "displacement\\s+\\$power\\s+integers >=0\\s+31")
  expect_manual_output_match(res, "turn\\s+\\$other\\s+integers >=0\\s+18")
  expect_manual_output_match(res, "length\\s+\\$other\\s+integers >=0\\s+47")
})

test_that("dvllist: manual example substitutes factor-variable interactions", {
  res <- run_manual_example(c(
    vl_list_setup,
    "vl substitute indepvars = i.vlcategorical##c.(power other)",
    "vl dir",
    "display \"INDEP=\" \"$indepvars\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\$indepvars\\s+factor-variable list")
  tag <- gsub("\\s+", " ", trimws(manual_tag(res, "INDEP")))
  expected <- paste(
    "i.rep78 i.foreign gear_ratio weight displacement price turn length",
    "i.rep78#c.gear_ratio i.rep78#c.weight i.rep78#c.displacement",
    "i.rep78#c.price i.rep78#c.turn i.rep78#c.length",
    "i.foreign#c.gear_ratio i.foreign#c.weight i.foreign#c.displacement",
    "i.foreign#c.price i.foreign#c.turn i.foreign#c.length"
  )
  expect_equal(tag, expected)
})
