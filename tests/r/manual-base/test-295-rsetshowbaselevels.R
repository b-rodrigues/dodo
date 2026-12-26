# Stata 19 Base Reference Manual — setshowbaselevels
# https://www.stata.com/manuals/rsetshowbaselevels.pdf
#
#   use "cholesterol2.dta", clear
#   generate x = race
#   regress chol race##agegrp x
#   set showemptycells off
#   set showomitted off
#   set showbaselevels all
#   regress chol race##agegrp x
#   set showemptycells
#   set showomitted
#   set showbaselevels
#   regress chol race##agegrp x
#   use "jaw.dta", clear
#   mvreg y1 y2 y3 = i.fracture
#   set fvwrap 2
#   mvreg y1 y2 y3 = i.fracture
#   set fvwrapon width
#   mvreg y1 y2 y3 = i.fracture
#   set fvlabel off
#   mvreg y1 y2 y3 = i.fracture
#   set fvlabel on
#   set fvwrap 1
#   set fvwrapon word
#   mvreg y1 y2 y3 = i.fracture

test_that("setshowbaselevels: manual example output", {
  res <- run_manual_example(
    c(
      'use "cholesterol2.dta", clear',
      "generate x = race",
      "regress chol race##agegrp x",
      "set showemptycells off",
      "set showomitted off",
      "set showbaselevels all",
      "regress chol race##agegrp x",
      "set showemptycells",
      "set showomitted",
      "set showbaselevels",
      "regress chol race##agegrp x"
    ),
    data = c("cholesterol2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+15751\\.6113\\s+13\\s+1211\\.66241\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+5022\\.71559\\s+56\\s+89\\.6913498\\s+R-squared\\s+=\\s+0\\.7582")
  expect_manual_output_match(res, "White\\s+12\\.84185\\s+5\\.989703\\s+2\\.14\\s+0\\.036\\s+\\.8430383\\s+24\\.84067")
  expect_manual_output_match(res, "Other\\s+-\\.167627\\s+5\\.989703\\s+-0\\.03\\s+0\\.978\\s+-12\\.16644\\s+11\\.83119")
  expect_equal(sum(grepl("White#20[–-]29\\s+0\\s+\\(empty\\)", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("\\bx\\s+0\\s+\\(omitted\\)", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("Black\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*10[–-]19\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("Black#10[–-]19\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
})

test_that("setshowbaselevels: Example 2 fvlabel, fvwrap, and fvwrapon (jaw.dta)", {
  res <- run_manual_example(
    c(
      'use "jaw.dta", clear',
      "mvreg y1 y2 y3 = i.fracture",
      "set fvwrap 2",
      "mvreg y1 y2 y3 = i.fracture",
      "set fvwrapon width",
      "mvreg y1 y2 y3 = i.fracture",
      "set fvlabel off",
      "mvreg y1 y2 y3 = i.fracture",
      "set fvlabel on",
      "set fvwrap 1",
      "set fvwrapon word",
      "mvreg y1 y2 y3 = i.fracture"
    ),
    data = c("jaw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Equation summary rows appear in all 5 mvreg tables.
  expect_equal(sum(grepl("y1\\s+27\\s+3\\s+10\\.42366\\s+0\\.2966\\s+5\\.060804\\s+0\\.0147", res$lines)), 5L, info = res$output)
  expect_equal(sum(grepl("y2\\s+27\\s+3\\s+6\\.325398\\s+0\\.1341\\s+1\\.858342\\s+0\\.1777", res$lines)), 5L, info = res$output)
  expect_equal(sum(grepl("y3\\s+27\\s+3\\s+5\\.976973\\s+0\\.1024\\s+1\\.368879\\s+0\\.2735", res$lines)), 5L, info = res$output)

  # Default (call 1) and restored defaults (call 5): fvlabel on, fvwrap 1, fvwrapon word.
  expect_equal(sum(grepl("Two compou\\.\\.\\s+-8\\.833333\\s+4\\.957441\\s+-1\\.78\\s+0\\.087\\s+-19\\.06499\\s+1\\.398322", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("One simple\\.\\.\\s+6\\s+5\\.394759\\s+1\\.11\\s+0\\.277\\s+-5\\.134235\\s+17\\.13423", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("Two compou\\.\\.\\s+-5\\.761905\\s+3\\.008327\\s+-1\\.92\\s+0\\.067\\s+-11\\.97079\\s+\\.446977", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("One simple\\.\\.\\s+-3\\.053571\\s+3\\.273705\\s+-0\\.93\\s+0\\.360\\s+-9\\.810166\\s+3\\.703023", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("Two compou\\.\\.\\s+4\\.261905\\s+2\\.842618\\s+1\\.50\\s+0\\.147\\s+-1\\.60497\\s+10\\.12878", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("One simple\\.\\.\\s+\\.9285714\\s+3\\.093377\\s+0\\.30\\s+0\\.767\\s+-5\\.455846\\s+7\\.312989", res$lines)), 2L, info = res$output)

  # set fvwrap 2 (call 2) and set fvwrapon width (call 3).
  expect_equal(sum(grepl("^\\s*Two compound\\s*$", res$lines)), 6L, info = res$output)
  expect_equal(sum(grepl("^\\s*fractures\\s+-8\\.833333\\s+4\\.957441\\s+-1\\.78\\s+0\\.087\\s+-19\\.06499\\s+1\\.398322", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("^\\s*fractures\\s+-5\\.761905\\s+3\\.008327\\s+-1\\.92\\s+0\\.067\\s+-11\\.97079\\s+\\.446977", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("^\\s*fractures\\s+4\\.261905\\s+2\\.842618\\s+1\\.50\\s+0\\.147\\s+-1\\.60497\\s+10\\.12878", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("^\\s*One simple\\s*$", res$lines)), 3L, info = res$output)
  expect_equal(sum(grepl("^\\s*fracture\\s+6\\s+5\\.394759\\s+1\\.11\\s+0\\.277\\s+-5\\.134235\\s+17\\.13423", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*fracture\\s+-3\\.053571\\s+3\\.273705\\s+-0\\.93\\s+0\\.360\\s+-9\\.810166\\s+3\\.703023", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*fracture\\s+\\.9285714\\s+3\\.093377\\s+0\\.30\\s+0\\.767\\s+-5\\.455846\\s+7\\.312989", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*One simple f\\s*$", res$lines)), 3L, info = res$output)
  expect_equal(sum(grepl("^\\s*racture\\s+6\\s+5\\.394759\\s+1\\.11\\s+0\\.277\\s+-5\\.134235\\s+17\\.13423", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*racture\\s+-3\\.053571\\s+3\\.273705\\s+-0\\.93\\s+0\\.360\\s+-9\\.810166\\s+3\\.703023", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*racture\\s+\\.9285714\\s+3\\.093377\\s+0\\.30\\s+0\\.767\\s+-5\\.455846\\s+7\\.312989", res$lines)), 1L, info = res$output)

  # set fvlabel off (call 4).
  expect_equal(sum(grepl("^\\s*2\\s+-8\\.833333\\s+4\\.957441\\s+-1\\.78\\s+0\\.087\\s+-19\\.06499\\s+1\\.398322", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*3\\s+6\\s+5\\.394759\\s+1\\.11\\s+0\\.277\\s+-5\\.134235\\s+17\\.13423", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*2\\s+-5\\.761905\\s+3\\.008327\\s+-1\\.92\\s+0\\.067\\s+-11\\.97079\\s+\\.446977", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*3\\s+-3\\.053571\\s+3\\.273705\\s+-0\\.93\\s+0\\.360\\s+-9\\.810166\\s+3\\.703023", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*2\\s+4\\.261905\\s+2\\.842618\\s+1\\.50\\s+0\\.147\\s+-1\\.60497\\s+10\\.12878", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*3\\s+\\.9285714\\s+3\\.093377\\s+0\\.30\\s+0\\.767\\s+-5\\.455846\\s+7\\.312989", res$lines)), 1L, info = res$output)

  # Intercept rows appear in all 5 mvreg tables.
  expect_equal(sum(grepl("_cons\\s+37\\s+3\\.939775\\s+9\\.39\\s+0\\.000\\s+28\\.8687\\s+45\\.1313", res$lines)), 5L, info = res$output)
  expect_equal(sum(grepl("_cons\\s+38\\.42857\\s+2\\.390776\\s+16\\.07\\s+0\\.000\\s+33\\.49425\\s+43\\.36289", res$lines)), 5L, info = res$output)
  expect_equal(sum(grepl("_cons\\s+58\\.57143\\s+2\\.259083\\s+25\\.93\\s+0\\.000\\s+53\\.90891\\s+63\\.23395", res$lines)), 5L, info = res$output)
})
