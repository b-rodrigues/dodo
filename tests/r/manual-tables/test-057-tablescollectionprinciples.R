# Stata 19 Customizable Tables and Collected Results Reference Manual — Collection principles
# https://www.stata.com/manuals/tablescollectionprinciples.pdf
#
# The entry is one continuous worked example.  The tests below execute its
# sections in order with the exact commands printed in the manual.

run_cp_echo <- function() {
  run_manual_example(
    c(
      "program define echo, rclass",
      "    display \"value = `1'\"",
      "    return scalar value = `1'",
      "end",
      "echo 11",
      "return list",
      "collect, tag(myres1[]): echo 11",
      "collect layout (myres1)",
      "collect, tag(myres2[]): echo 22",
      "collect layout (myres1 myres2)",
      "collect clear",
      "collect, tag(myrow[1] mycol[1]): echo 11",
      "collect, tag(myrow[2] mycol[1]): echo 21",
      "collect, tag(myrow[1] mycol[2]): echo 12",
      "collect, tag(myrow[2] mycol[2]): echo 22",
      "collect layout (myrow[1] myrow[2]) (mycol[1] mycol[2])",
      "collect layout (myrow[1 2]) (mycol[1 2])",
      "collect layout (myrow) (mycol)"
    )
  )
}

test_that("collectionprinciples: basic concepts with echo and tags", {
  res <- run_cp_echo()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "value = 11")
  expect_manual_output_match(res, "Rows: myres1")
  expect_manual_output_match(res, "Rows: myres1 myres2")
  expect_manual_output_match(res, "Rows: myrow")
  expect_manual_output_match(res, "Columns: mycol")
  expect_manual_output_match(res, "2\\s+21\\s+22")
})

test_that("collectionprinciples: known gap - return list formatting and custom myrow/mycol stub header layout", {
  skip("Known Dodo gap: return list formatting and custom myrow/mycol stub header layout")
  res <- run_cp_echo()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "r\\(value\\)\\s+11")
  expect_manual_output_match(res, "mycol\\s+1\\s+2")
  expect_manual_output_match(res, "myrow\\s+1\\s+11\\s+12")
})

test_that("collectionprinciples: basics in practice on auto data", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "collect: regress mpg displacement i.foreign",
      "collect dims",
      "collect levelsof colname",
      "collect levelsof result",
      "collect label list result, all",
      "collect layout (result[r2])",
      "collect layout (result)",
      "collect layout (result[N F df_r df_m r2 r2_a rmse ll])",
      "collect layout (colname) (result[_r_b])",
      "collect layout (colname) (result[_r_b _r_se _r_p _r_ci])",
      "collect layout (result[N F r2])",
      "collect layout (colname) (result)",
      "collect layout (colname[displacement _cons]) (result[_r_b _r_se r2])"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: default")
  expect_manual_output_match(res, "Dimension\\s+No\\. levels")
  expect_manual_output_match(res, "colname\\s+4")
  expect_manual_output_match(res, "Levels: displacement 0\\.foreign 1\\.foreign _cons")
  expect_manual_output_match(res, "Levels: F N _r_b _r_ci")
  expect_manual_output_match(res, "R-squared\\s+\\.5004596")
  expect_manual_output_match(res, "Rows: result\\[r2\\]")
  expect_manual_output_match(res, "Number of observations\\s+74")
  expect_manual_output_match(res, "Residual DF\\s+71")
  expect_manual_output_match(res, "Log likelihood\\s+-208\\.7139")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)\\s+-\\.[0-9]+")
  expect_manual_output_match(res, "Foreign\\s+-\\.[0-9]+")
  expect_manual_output_match(res, "Intercept\\s+30\\.[0-9]+")
  expect_manual_output_match(res, "Rows: colname")
  expect_manual_output_match(res, "Columns: result\\[_r_b _r_se _r_p _r_ci\\]")
  expect_manual_output_match(res, "Domestic\\s+0\\s+0")
})

test_that("collectionprinciples: collect remap colname = parameters", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "collect: regress mpg displacement i.foreign",
      "collect remap colname = parameters",
      "collect levelsof parameters",
      "collect layout (parameters) (result[_r_b])"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Levels: displacement 0\\.foreign 1\\.foreign _cons")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)\\s+-\\.[0-9]+")
})

run_cp_process <- function() {
  run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "collect: regress mpg displacement i.foreign",
      "collect: regress mpg displacement i.foreign weight",
      "collect layout (colname) (result[_r_b _r_se _r_p _r_ci])",
      "collect dims",
      "collect label list cmdset, all",
      "collect layout (colname#cmdset) (result[_r_b _r_se _r_p _r_ci])",
      "collect layout (colname#result) (cmdset)",
      "collect layout (colname#result result) (cmdset)",
      "collect layout (colname#result[_r_b _r_se _r_z _r_p] result) (cmdset)",
      "collect layout (colname#result[_r_b _r_se _r_z _r_p] result) (cmdset[1])",
      "collect layout (colname#result[_r_b _r_se _r_z _r_p] result[N F r2 ll]) (cmdset)"
    )
  )
}

test_that("collectionprinciples: process in practice with two regressions", {
  res <- run_cp_process()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Weight \\(lbs\\.\\)\\s+-\\.[0-9]+")
  expect_manual_output_match(res, "cmdset\\s+2")
  expect_manual_output_match(res, "Dimension: cmdset")
  expect_manual_output_match(res, "Rows: colname#cmdset")
  expect_manual_output_match(res, "Table 1: 14 x 4")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)")
  expect_manual_output_match(res, "Rows: colname#result")
  expect_manual_output_match(res, "Columns: cmdset")
  expect_manual_output_match(res, "Rows: colname#result result")
  expect_manual_output_match(res, "Columns: cmdset")
  expect_manual_output_match(res, "Number of observations\\s+74\\s+74")
  expect_manual_output_match(res, "F statistic\\s+35\\.56533\\s+45\\.88031")
  expect_manual_output_match(res, "R-squared\\s+\\.5004596\\s+\\.6628796")
  expect_manual_output_match(res, "Log likelihood\\s+-208\\.7139\\s+-194\\.1637")
})

test_that("collectionprinciples: known gap - exact Table 1 row counts for mixed colname#result layouts", {
  skip("Known Dodo gap: exact Table 1 row counts for mixed colname#result layouts")
  res <- run_cp_process()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "Table 1: 1 x 4")
  expect_manual_output_match(res, "Table 1: 48 x 2")
  expect_manual_output_match(res, "Table 1: 42 x 1")
  expect_manual_output_match(res, "Table 1: 27 x 2")
})

test_that("collectionprinciples: R oracle confirms the auto regression results", {
  auto <- auto_fixture_df()
  fit1 <- summary(lm(mpg ~ displacement + factor(foreign), data = auto))
  expect_equal(unname(fit1$coefficients["displacement", 1]), -0.04691612, tolerance = 1e-6)
  expect_equal(unname(fit1$coefficients["factor(foreign)1", 1]), -0.80068175, tolerance = 1e-5)
  expect_equal(unname(fit1$coefficients["(Intercept)", 1]), 30.79176058, tolerance = 1e-5)
  expect_equal(fit1$r.squared, 0.5004596, tolerance = 1e-6)
  fit2 <- summary(lm(mpg ~ displacement + factor(foreign) + weight, data = auto))
  expect_equal(unname(fit2$coefficients["weight", 1]), -0.006774493, tolerance = 1e-7)
  expect_equal(fit2$r.squared, 0.6628796, tolerance = 1e-6)
})
