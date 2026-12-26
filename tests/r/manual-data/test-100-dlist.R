# Stata 19 Data Management Reference Manual — list
# https://www.stata.com/manuals/dlist.pdf
#
# Example 1:
#   use "auto.dta"
#   list in 1/2
#   list make mpg weight displ rep78 in 1/5
# Example 2:
#   list make mpg weight displ foreign in 46/55, noobs
#   list make mpg weight displ foreign in 46/55, noobs sepby(foreign)
# Example 3:
#   list make mpg weight displ foreign in 46/55, divider separator(2)
#   list make mpg weight displ foreign in 46/55, divider sep(2) abbreviate(12)
#   list foreign in 51/55
#   list foreign in 51/55, nolabel
# Example 4:
#   use "auto.dta"
#   sort make
#   list make weight in 1/15, sepbyexp(substr(make,1,1))
#   sort weight
#   list make weight in 1/10, sepbyexp(floor(weight/1000))
#   use "tsline2.dta"
#   sort day
#   generate dow = dow(day)
#   list day dow in 1/14, sepbyexp(dow==0 | dow==6)

test_that("dlist: manual example 1 lists auto in display and table formats", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "list in 1/2",
    "list make mpg weight displ rep78 in 1/5"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "AMC Concord\\s+4,099\\s+22\\s+3\\s+2\\.5\\s+11\\s+2,930\\s+186")
  expect_manual_output_match(res, "turn\\s+displa~t\\s+gear_r~o\\s+foreign")
  expect_manual_output_match(res, "40\\s+121\\s+3\\.58\\s+Domestic")
  expect_manual_output_match(res, "AMC Pacer\\s+4,749\\s+17\\s+3\\s+3\\.0\\s+11\\s+3,350\\s+173")
  expect_manual_output_match(res, "40\\s+258\\s+2\\.53\\s+Domestic")
  expect_manual_output_match(res, "make\\s+mpg\\s+weight\\s+displa~t\\s+rep78")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+22\\s+2,930\\s+121\\s+3")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\s+17\\s+3,350\\s+258\\s+3")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+22\\s+2,640\\s+121\\s+\\.")
  expect_manual_output_match(res, "4\\.\\s+Buick Century\\s+20\\s+3,250\\s+196\\s+3")
  expect_manual_output_match(res, "5\\.\\s+Buick Electra\\s+15\\s+4,080\\s+350\\s+4")
})

test_that("dlist: manual example 2 hides observation numbers and separates by foreign", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "list make mpg weight displ foreign in 46/55, noobs",
    "list make mpg weight displ foreign in 46/55, noobs sepby(foreign)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Plym\\. Volare\\s+18\\s+3,330\\s+225\\s+Domestic")
  expect_manual_output_match(res, "^\\s*Pont\\. Catalina\\s+18\\s+3,700\\s+231\\s+Domestic")
  expect_manual_output_match(res, "^\\s*BMW 320i\\s+25\\s+2,650\\s+121\\s+Foreign")
  expect_manual_output_no_match(res, "46\\.\\s+Plym\\. Volare")
})

test_that("dlist: manual example 3 uses divider, separator, abbreviate, and nolabel", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "list make mpg weight displ foreign in 46/55, divider separator(2)",
    "list make mpg weight displ foreign in 46/55, divider sep(2) abbreviate(12)",
    "list foreign in 51/55",
    "list foreign in 51/55, nolabel"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "46\\.\\s+Plym\\. Volare\\s+18\\s+3,330\\s+225\\s+Domestic")
  expect_manual_output_match(res, "55\\.\\s+BMW 320i\\s+25\\s+2,650\\s+121\\s+Foreign")
  expect_manual_output_match(res, "make\\s+mpg\\s+weight\\s+displacement\\s+foreign")
  expect_manual_output_match(res, "51\\.\\s+Domestic")
  expect_manual_output_match(res, "52\\.\\s+Domestic")
  expect_manual_output_match(res, "53\\.\\s+Foreign")
  expect_manual_output_match(res, "51\\.\\s+0\\s*$")
  expect_manual_output_match(res, "52\\.\\s+0\\s*$")
  expect_manual_output_match(res, "53\\.\\s+1\\s*$")
  expect_manual_output_match(res, "54\\.\\s+1\\s*$")
  expect_manual_output_match(res, "55\\.\\s+1\\s*$")
})

test_that("dlist: manual example 4 uses sepbyexp expressions", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "sort make",
    "list make weight in 1/15, sepbyexp(substr(make,1,1))",
    "sort weight",
    "list make weight in 1/10, sepbyexp(floor(weight/1000))"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+2,930")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+2,640")
  expect_manual_output_match(res, "4\\.\\s+Audi 5000\\s+2,830")
  expect_manual_output_match(res, "5\\.\\s+Audi Fox\\s+2,070")
  expect_manual_output_match(res, "6\\.\\s+BMW 320i\\s+2,650")
  expect_manual_output_match(res, "15\\.\\s+Cad\\. Eldorado\\s+3,900")
  expect_manual_output_match(res, "1\\.\\s+Honda Civic\\s+1,760")
  expect_manual_output_match(res, "7\\.\\s+VW Scirocco\\s+1,990")
  expect_manual_output_match(res, "8\\.\\s+Datsun 210\\s+2,020")
  expect_manual_output_match(res, "10\\.\\s+Subaru\\s+2,050")
})

test_that("dlist: manual example 4 lists weekday/weekend dates from tsline2", {
  res <- run_manual_example(
    c(
      "use \"tsline2.dta\"",
      "sort day",
      "generate dow = dow(day)",
      "list day dow in 1/14, sepbyexp(dow==0 | dow==6)"
    ),
    data = c("tsline2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+01jan2002\\s+2")
  expect_manual_output_match(res, "4\\.\\s+04jan2002\\s+5")
  expect_manual_output_match(res, "5\\.\\s+05jan2002\\s+6")
  expect_manual_output_match(res, "6\\.\\s+06jan2002\\s+0")
  expect_manual_output_match(res, "7\\.\\s+07jan2002\\s+1")
  expect_manual_output_match(res, "12\\.\\s+12jan2002\\s+6")
  expect_manual_output_match(res, "13\\.\\s+13jan2002\\s+0")
  expect_manual_output_match(res, "14\\.\\s+14jan2002\\s+1")
})

test_that("dlist: R oracle confirms the manual auto rows", {
  d <- manual_read_df("auto")
  d$make <- trimws(d$make)
  expect_equal(d$make[1:5], c(
    "AMC Concord", "AMC Pacer", "AMC Spirit", "Buick Century", "Buick Electra"
  ))
  expect_equal(d$mpg[1:5], c(22, 17, 22, 20, 15))
  expect_equal(d$weight[1:5], c(2930, 3350, 2640, 3250, 4080))
  expect_equal(d$displacement[1:5], c(121, 258, 121, 196, 350))
  expect_true(is.na(d$rep78[3]))
  expect_equal(d$make[46:55], c(
    "Plym. Volare", "Pont. Catalina", "Pont. Firebird", "Pont. Grand Prix",
    "Pont. Le Mans", "Pont. Phoenix", "Pont. Sunbird", "Audi 5000",
    "Audi Fox", "BMW 320i"
  ))
  expect_equal(d$foreign[51:55], c(0, 0, 1, 1, 1))
})
