# Stata 19 Item Response Theory Reference Manual — irt 2pl
# https://www.stata.com/manuals/irtirt2pl.pdf
#
# Example 1: Fitting a 2PL model on masc1.dta (full table, estat report byparm
#   sort(a), irtgraph icc q7 q1 blocation, irtgraph tcc thetalines(-1.96 0 1.96)).

test_that("IRT manual 005 irt 2pl: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "list in 1/5",
      "irt 2pl q1-q9",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_RANK=" %16.12g e(rank)',
      'display "E_MODEL1=" e(model1)',
      'display "E_CONVERGED=" %16.12g e(converged)',
      "estat report, byparm sort(a)",
      "irtgraph icc q7 q1, blocation",
      'graph export "ex1_icc_q7_q1.svg", replace',
      'display "ICC_XVALS=" r(xvals)',
      "irtgraph tcc, thetalines(-1.96 0 1.96)",
      'graph export "ex1_tcc.svg", replace',
      'display "TCC_YVALS=" r(yvals)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-4118\\.4697")
  expect_manual_num_approx(res, "E_N", 800, tol = 0)
  expect_manual_num_approx(res, "E_LL", -4118.4697, tol = 1e-3)
  expect_manual_num_approx(res, "E_RANK", 18, tol = 0)
  expect_manual_num_approx(res, "E_CONVERGED", 1, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "2pl")

  # Sorted by ascending discrimination in estat report, byparm sort(a)
  exp_a <- list(
    q7 = c(0.3556064, 0.1113146, 3.19, 0.001, 0.1374337, 0.5737791),
    q9 = c(0.6378452, 0.1223972, 5.21, 0.000, 0.3979512, 0.8777392),
    q2 = c(0.6576171, 0.1161756, 5.66, 0.000, 0.4299171, 0.885317),
    q4 = c(0.8186403, 0.1284832, 6.37, 0.000, 0.5668179, 1.070463),
    q5 = c(0.8956621, 0.1535128, 5.83, 0.000, 0.5947825, 1.196542),
    q3 = c(0.9245051, 0.1569806, 5.89, 0.000, 0.6168289, 1.232181),
    q6 = c(0.9828441, 0.147888, 6.65, 0.000, 0.6929889, 1.272699),
    q8 = c(1.399926, 0.233963, 5.98, 0.000, 0.9413668, 1.858485),
    q1 = c(1.615292, 0.2436467, 6.63, 0.000, 1.137754, 2.092831)
  )
  exp_b <- list(
    q7 = c(2.840278, 0.8717471, 3.26, 0.001, 1.131685, 4.548871),
    q9 = c(-1.508254, 0.2787386, -5.41, 0.000, -2.054571, -0.9619361),
    q2 = c(-0.1513023, 0.1202807, -1.26, 0.208, -0.3870481, 0.0844435),
    q4 = c(0.3296791, 0.1076105, 3.06, 0.002, 0.1187663, 0.5405919),
    q5 = c(1.591164, 0.2325918, 6.84, 0.000, 1.135293, 2.047036),
    q3 = c(-1.70918, 0.242266, -7.05, 0.000, -2.184012, -1.234347),
    q6 = c(0.622954, 0.1114902, 5.59, 0.000, 0.4044373, 0.8414708),
    q8 = c(-1.714416, 0.1925531, -8.90, 0.000, -2.091814, -1.337019),
    q1 = c(-0.4745635, 0.074638, -6.36, 0.000, -0.6208513, -0.3282757)
  )
  for (nm in names(exp_a)) {
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_a[[nm]], tol = 2e-3, label = paste0(nm, ":a"))
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_b[[nm]], tol = 5e-3, label = paste0(nm, ":b"))
  }

  icc_x <- manual_num_vec(res, "ICC_XVALS")
  expect_true(all(abs(sort(icc_x) - c(-0.4745635, 2.840278)) <= 0.02))

  tcc_y <- manual_num_vec(res, "TCC_YVALS")
  expect_equal(length(tcc_y), 3L)
  expect_true(all(abs(sort(tcc_y) - c(2.00, 4.92, 7.23)) <= 0.03),
              info = paste("Unexpected 2PL TCC yvals:", paste(tcc_y, collapse = " ")))

  expect_manual_plot_saved(res, "ex1_icc_q7_q1.svg")
  expect_manual_plot_saved(res, "ex1_tcc.svg")
})
