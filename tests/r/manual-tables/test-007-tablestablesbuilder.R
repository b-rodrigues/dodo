# Stata 19 Customizable Tables and Collected Results Reference Manual — Tables Builder
# https://www.stata.com/manuals/tablestablesbuilder.pdf
#
# The executable example behind the multiway-table discussion is:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . table (sex agegrp) (region)
# Printed counts include:
#   Male 20- 29   204  340  290  282  1,116
#   Male 30- 39   169  199  200  202    770
#   Female 20- 29 240  344  299  321  1,204
#   Total 20- 29  444  684  589  603  2,320
#   Total         2,096 2,774 2,853 2,628 10,351

test_that("tablesbuilder: manual multiway table example", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (sex agegrp) (region)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Region")
  expect_manual_output_match(res, "NE\\s+MW\\s+S\\s+W\\s+Total")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+204\\s+340\\s+290\\s+282\\s+1,116")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+169\\s+199\\s+200\\s+202\\s+770")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+240\\s+344\\s+299\\s+321\\s+1,204")
  expect_manual_output_match(res, "Total\\s+2,096\\s+2,774\\s+2,853\\s+2,628\\s+10,351")
})

test_that("tablesbuilder: R oracle reproduces the three-way counts", {
  d <- manual_read_df("nhanes2l")
  tab <- table(factor(d$sex), factor(d$agegrp), factor(d$region))
  expect_equal(sum(tab), 10351L)
  expect_equal(as.integer(tab[1, 1, ]), c(204, 340, 290, 282))
  expect_equal(as.integer(tab[1, 2, ]), c(169, 199, 200, 202))
  expect_equal(as.integer(tab[2, 1, ]), c(240, 344, 299, 321))
  expect_equal(as.integer(apply(tab, c(2, 3), sum)[1, ]), c(444, 684, 589, 603))
  expect_equal(as.integer(apply(tab, 3, sum)), c(2096, 2774, 2853, 2628))
})
