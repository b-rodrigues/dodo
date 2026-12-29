# Stata 19 Item Response Theory Reference Manual — diflogistic
# https://www.stata.com/manuals/irtdiflogistic.pdf
#
# Example 1: Logistic regression test for uniform and nonuniform DIF on masc2.dta.

test_that("IRT manual 029 diflogistic: example 1 table, replay maxp(.05), and stored results", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "tabulate female",
      "diflogistic q1-q9, group(female)",
      'display "R_CMD=" r(cmd)',
      'display "R_GROUP=" r(group)',
      'display "R_ITEMS=" r(items)',
      "matrix list r(dif)",
      "matrix list r(_N)",
      'display "MAXP_BEGIN"',
      "diflogistic, maxp(.05)",
      'display "OPTS_BEGIN"',
      "diflogistic q1-q9, group(female) items(q1 q4) sformat(%9.3f) pformat(%9.5f)"
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic regression DIF analysis")
  expect_equal(manual_tag(res, "R_CMD"), "diflogistic")
  expect_equal(manual_tag(res, "R_GROUP"), "female")

  # All 9 rows exact to 0.01 / 0.0001
  exp_rows <- list(
    q1 = c(1.03, 0.3092, 13.20, 0.0003),
    q2 = c(1.39, 0.2388, 1.80, 0.1793),
    q3 = c(0.39, 0.5316, 6.90, 0.0086),
    q4 = c(7.25, 0.0071, 4.89, 0.0270),
    q5 = c(2.29, 0.1300, 5.91, 0.0150),
    q6 = c(1.18, 0.2780, 0.43, 0.5117),
    q7 = c(0.04, 0.8352, 2.61, 0.1064),
    q8 = c(0.96, 0.3270, 2.24, 0.1347),
    q9 = c(0.23, 0.6285, 2.23, 0.1352)
  )
  for (nm in names(exp_rows)) {
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_rows[[nm]], tol = 0.01, label = nm)
  }

  # Replay with maxp(.05): only q1, q3, q4, q5; q4 suppresses Uniform with `. .`
  mp <- manual_section(res, "MAXP_BEGIN", "OPTS_BEGIN")
  expect_manual_output_match(mp, "^\\s*q1\\s+\\.\\s+\\.\\s+13\\.20\\s+0\\.0003\\s*$")
  expect_manual_output_match(mp, "^\\s*q3\\s+\\.\\s+\\.\\s+6\\.90\\s+0\\.0086\\s*$")
  expect_manual_output_match(mp, "^\\s*q4\\s+7\\.25\\s+0\\.0071\\s+\\.\\s+\\.\\s*$")
  expect_manual_output_match(mp, "^\\s*q5\\s+\\.\\s+\\.\\s+5\\.91\\s+0\\.0150\\s*$")
  for (omitted in c("q2", "q6", "q7", "q8", "q9")) {
    expect_false(any(grepl(paste0("^\\s*", omitted, "\\s+"), mp$lines)),
                 info = paste("Expected", omitted, "to be suppressed by maxp(.05)"))
  }

  # items() + custom formats
  op <- manual_section(res, "OPTS_BEGIN")
  expect_manual_output_match(op, "^\\s*q1\\s+1\\.03[0-9]\\s+0\\.309")
  expect_manual_output_match(op, "^\\s*q4\\s+7\\.2[0-9]{2}\\s+0\\.007")
  expect_false(any(grepl("^\\s*q2\\s+", op$lines)))
})
