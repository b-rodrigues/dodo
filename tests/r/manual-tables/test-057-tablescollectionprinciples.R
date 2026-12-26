# Stata 19 Customizable Tables and Collected Results Reference Manual — Collection principles
# https://www.stata.com/manuals/tablescollectionprinciples.pdf
#
# Basic concepts example:
#   . collect, tag(myrow[1] mycol[1]): echo 11
#   . collect, tag(myrow[2] mycol[1]): echo 21
#   . collect, tag(myrow[1] mycol[2]): echo 12
#   . collect, tag(myrow[2] mycol[2]): echo 22
#   . collect layout (myrow) (mycol)
#
# Basics in practice example:
#   . use auto
#   . collect: regress mpg displacement i.foreign
#   . collect layout (result[r2])
#   . collect layout (colname) (result[_r_b _r_se _r_p _r_ci])
# Later adds a second regression with weight:
#   . collect: regress mpg displacement i.foreign weight
#   . collect layout (colname#result[_r_b _r_se _r_p _r_ci]) (cmdset)
#   . collect layout (colname#result[_r_b _r_se _r_z _r_p] result[N F r2 ll]) (cmdset)

test_that("collectionprinciples: echo tags form a two-way table", {
  res <- run_manual_example(
    c(
      "collect clear",
      "collect, tag(myrow[1] mycol[1]): echo 11",
      "collect, tag(myrow[2] mycol[1]): echo 21",
      "collect, tag(myrow[1] mycol[2]): echo 12",
      "collect, tag(myrow[2] mycol[2]): echo 22",
      "collect layout (myrow) (mycol)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Rows: myrow")
  expect_manual_output_match(res, "Columns: mycol")
  expect_manual_output_match(res, "mycol\\s+1\\s+2")
  expect_manual_output_match(res, "myrow\\s+1\\s+11\\s+12")
  expect_manual_output_match(res, "2\\s+21\\s+22")
})

test_that("collectionprinciples: auto regression layout shows tags and dimensions", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "collect: regress mpg displacement i.foreign",
      "collect dims",
      "collect levelsof colname",
      "collect levelsof result",
      "collect layout (result[r2])",
      "collect layout (colname) (result[_r_b _r_se _r_p _r_ci])"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: default")
  expect_manual_output_match(res, "Dimension\\s+No\\. levels")
  expect_manual_output_match(res, "displacement\\s+0\\.foreign\\s+1\\.foreign\\s+_cons")
  expect_manual_output_match(res, "R-squared\\s+\\.5004596")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)\\s+-\\.0469161\\s+\\.0066931\\s+0\\.000\\s+-\\.0602618\\s+-\\.0335704")
  expect_manual_output_match(res, "Domestic\\s+0\\s+0")
  expect_manual_output_match(res, "Foreign\\s+-\\.8006817\\s+1\\.335711\\s+0\\.551\\s+-3\\.464015\\s+1\\.862651")
  expect_manual_output_match(res, "Intercept\\s+30\\.79176\\s+1\\.666592\\s+0\\.000\\s+27\\.46867\\s+34\\.11485")
})

test_that("collectionprinciples: second regression requires the cmdset dimension", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "quietly: collect: regress mpg displacement i.foreign",
      "quietly: collect: regress mpg displacement i.foreign weight",
      "collect layout (colname) (result[_r_b _r_se _r_p _r_ci])",
      "collect layout (colname#result[_r_b _r_se _r_p _r_ci]) (cmdset)",
      "collect layout (colname#result[_r_b _r_se _r_z _r_p] result[N F r2 ll]) (cmdset)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Table 1: 1 x 4")
  expect_manual_output_match(res, "Weight \\(lbs\\.\\)\\s+-\\.0067745\\s+\\.0011665\\s+0\\.000\\s+-\\.0091011\\s+-\\.0044479")
  expect_manual_output_match(res, "Table 1: 14 x 4")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)")
  expect_manual_output_match(res, "Table 1: 27 x 2")
  expect_manual_output_match(res, "Number of observations\\s+74\\s+74")
  expect_manual_output_match(res, "F statistic\\s+35\\.56533\\s+45\\.88031")
  expect_manual_output_match(res, "R-squared\\s+\\.5004596\\s+\\.6628796")
  expect_manual_output_match(res, "Log likelihood\\s+-208\\.7139\\s+-194\\.1637")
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
