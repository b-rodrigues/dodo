# Stata 19 Item Response Theory Reference Manual — difmh
# https://www.stata.com/manuals/irtdifmh.pdf
#
# Example 1: MH test of uniform DIF on masc2.dta (Yates default, replay maxp(.05),
#   noyates, level(90), items(), stored results).

test_that("IRT manual 030 difmh: example 1 table, replay maxp(.05), and stored results", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "tabulate female",
      "difmh q1-q9, group(female)",
      'display "R_CMD=" r(cmd)',
      'display "R_GROUP=" r(group)',
      'display "R_N=" %16.12g r(N)',
      'display "R_LEVEL=" %16.12g r(level)',
      'display "R_YATES=" %16.12g r(yates)',
      "matrix list r(dif)",
      "matrix list r(sigma2)",
      "matrix list r(_N)",
      'display "MAXP_BEGIN"',
      "difmh, maxp(.05)",
      'display "NOYATES_BEGIN"',
      "difmh q1-q9, group(female) noyates level(90) items(q1 q4)",
      'display "R_YATES_NO=" %16.12g r(yates)',
      'display "R_LEVEL_90=" %16.12g r(level)'
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mantel-Haenszel DIF analysis")
  expect_equal(manual_tag(res, "R_CMD"), "difmh")
  expect_equal(manual_tag(res, "R_GROUP"), "female")
  expect_manual_num_approx(res, "R_N", 1500, tol = 0)
  expect_manual_num_approx(res, "R_LEVEL", 95, tol = 0)
  expect_manual_num_approx(res, "R_YATES", 1, tol = 0)

  # All 9 rows: chi2, prob, OR, lb, ub
  exp_rows <- list(
    q1 = c(12.47, 0.0004, 1.6053, 1.2395, 2.0790),
    q2 = c(1.79, 0.1813, 1.1809, 0.9354, 1.4907),
    q3 = c(6.58, 0.0103, 1.4543, 1.0993, 1.9238),
    q4 = c(3.86, 0.0496, 0.7879, 0.6241, 0.9947),
    q5 = c(5.00, 0.0253, 0.7011, 0.5189, 0.9472),
    q6 = c(0.49, 0.4835, 1.1046, 0.8567, 1.4243),
    q7 = c(1.77, 0.1836, 0.8359, 0.6500, 1.0750),
    q8 = c(2.09, 0.1478, 0.7761, 0.5615, 1.0727),
    q9 = c(2.03, 0.1546, 0.8294, 0.6479, 1.0618)
  )
  for (nm in names(exp_rows)) {
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_rows[[nm]], tol = 0.01, label = nm)
  }

  # Replay maxp(.05): only q1, q3, q4, q5
  mp <- manual_section(res, "MAXP_BEGIN", "NOYATES_BEGIN")
  for (kept in c("q1", "q3", "q4", "q5")) {
    expect_true(any(grepl(paste0("^\\s*", kept, "\\s+"), mp$lines)))
  }
  for (omitted in c("q2", "q6", "q7", "q8", "q9")) {
    expect_false(any(grepl(paste0("^\\s*", omitted, "\\s+"), mp$lines)))
  }

  # noyates, level(90), items(q1 q4)
  ny <- manual_section(res, "NOYATES_BEGIN")
  expect_manual_num_approx(ny, "R_YATES_NO", 0, tol = 0)
  expect_manual_num_approx(ny, "R_LEVEL_90", 90, tol = 0)
  expect_false(any(grepl("^\\s*q2\\s+", ny$lines)))
})
