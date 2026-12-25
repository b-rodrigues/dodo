# Stata 19 Base Reference Manual — estimates table
# https://www.stata.com/manuals/restimatestable.pdf
#
# Examples 1-3 on auto.dta:
#   regress mpg weight
#   regress mpg weight displ; estimates table
#   regress mpg weight displ; estimates store base
#   regress mpg weight displ i.foreign; estimates store alt
#   qreg mpg weight displ i.foreign; estimates store qreg
#   estimates table base alt qreg, stats(r2)
#   estimates table alt, b(%5.4f) se(%5.4f) varlabel

test_that("estimates table: manual examples 1-3 formatted tables and stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight",
      "regress mpg weight displ",
      "estimates table",
      "regress mpg weight displ",
      "estimates store base",
      "regress mpg weight displ i.foreign",
      "estimates store alt",
      "qreg mpg weight displ i.foreign",
      "estimates store qreg",
      "estimates table base alt qreg, stats(r2)",
      'display "TABLE_NAMES=" r(names)',
      "matrix TABCOEF = r(coef)",
      'display "TABLE_BWEIGHT=" TABCOEF[1, 1]',
      'display "TABLE_BALT=" TABCOEF[1, 3]',
      "matrix TABSTATS = r(stats)",
      'display "TABLE_R2_BASE=" TABSTATS[1, 1]',
      'display "TABLE_R2_ALT=" TABSTATS[1, 2]',
      "estimates table alt, b(%5.4f) se(%5.4f) varlabel"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: active estimates only.
  expect_manual_output_match(res, "Variable\\s+Active")
  expect_manual_output_match(res, "weight\\s+-\\s*\\.00656711")
  expect_manual_output_match(res, "displacement\\s+\\.00528078")
  expect_manual_output_match(res, "_cons\\s+40\\.084522")

  # Example 2: three stored models side-by-side with r2.
  expect_manual_output_match(res, "Variable\\s+base\\s+alt\\s+qreg")
  expect_manual_output_match(res, "weight\\s+-\\s*\\.00656711\\s+-\\s*\\.00677449\\s+-\\s*\\.00595056")
  expect_manual_output_match(res, "displacement\\s+\\.00528078\\s+\\.00192865\\s+\\.00018552")
  # qreg median regression on auto.dta has a non-unique optimal face (L1 = 155.7968704000
  # at both -2.1326005 and -2.136627), so accept either exact minimizer.
  expect_manual_output_match(res, "Foreign\\s+-1\\.6006312\\s+-2\\.13(26005|6627)")
  expect_manual_output_match(res, "_cons\\s+40\\.084522\\s+41\\.847949\\s+39\\.213348")
  expect_manual_output_match(res, "r2\\s+\\.6529307\\s+\\.66287957")

  # Example 3: formatted b/se with variable labels.
  expect_manual_output_match(res, "Weight \\(lbs\\.\\)\\s+-0\\.0068")
  expect_manual_output_match(res, "0\\.0012")
  expect_manual_output_match(res, "Displacement \\(cu\\. in\\.\\)\\s+0\\.0019")
  expect_manual_output_match(res, "0\\.0101")
  expect_manual_output_match(res, "Car origin")
  expect_manual_output_match(res, "Foreign\\s+-1\\.6006")
  expect_manual_output_match(res, "1\\.1136")
  expect_manual_output_match(res, "Constant\\s+41\\.8479")
  expect_manual_output_match(res, "2\\.3507")
  expect_manual_output_match(res, "Legend: b/se")

  expect_identical(manual_tag(res, "TABLE_NAMES"), "base alt qreg")
  expect_equal(manual_num(res, "TABLE_BWEIGHT"), -0.00656711, tolerance = 5e-7)
  expect_equal(manual_num(res, "TABLE_BALT"), -0.00677449, tolerance = 5e-7)
  expect_equal(manual_num(res, "TABLE_R2_BASE"), 0.6529307, tolerance = 5e-6)
  expect_equal(manual_num(res, "TABLE_R2_ALT"), 0.66287957, tolerance = 5e-6)
})

test_that("estimates table: R oracle reproduces OLS rows and model R2", {
  a <- as.data.frame(manual_auto_df())
  a$foreign_num <- as.numeric(a$foreign)
  base <- lm(mpg ~ weight + displacement, data = a)
  alt <- lm(mpg ~ weight + displacement + foreign_num, data = a)

  expect_equal(unname(coef(base)),
               c(40.084522, -0.00656711, 0.00528078), tolerance = 5e-5)
  expect_equal(unname(coef(alt)),
               c(41.847949, -0.00677449, 0.00192865, -1.6006312),
               tolerance = 5e-5)
  expect_equal(summary(base)$r.squared, 0.6529307, tolerance = 5e-6)
  expect_equal(summary(alt)$r.squared, 0.66287957, tolerance = 5e-6)
})
