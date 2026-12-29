# Stata 19 Item Response Theory Reference Manual — irt 3pl
# https://www.stata.com/manuals/irtirt3pl.pdf
#
# Example 1: Fitting a 3PL model with common pseudoguessing parameter on masc1.dta.

test_that("IRT manual 007 irt 3pl: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "list in 1/5",
      "irt 3pl q1-q9",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_RANK=" %16.12g e(rank)',
      'display "E_MODEL1=" e(model1)',
      'display "E_SEPGUESS1=" %16.12g e(sepguess1)',
      "estat report, byparm sort(b)",
      "irtgraph icc q7, blocation ylabel(0 0.09 0.545 1)",
      'graph export "ex1_icc_q7.svg", replace',
      "irtgraph tcc, thetalines(-1.96 0 1.96)",
      'graph export "ex1_tcc.svg", replace',
      'display "TCC_YVALS=" r(yvals)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Three-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-4116\\.3404")
  expect_manual_num_approx(res, "E_N", 800, tol = 0)
  expect_manual_num_approx(res, "E_LL", -4116.3404, tol = 2e-3)
  expect_manual_num_approx(res, "E_RANK", 19, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "3pl")

  # Guess row omits z and P>|z|: coef, se, ll, ul
  expect_manual_row_approx(res, "^\\s*Guess\\s+", c(0.0904473, 0.0359669, 0.0199534, 0.1609412), tol = 3e-3, label = "Guess")

  exp_a <- list(
    q8 = c(1.436069, 0.2482751, 5.78, 0.000, 0.9494586, 1.922679),
    q3 = c(0.9674965, 0.1682051, 5.75, 0.000, 0.6378205, 1.297172),
    q9 = c(0.6772551, 0.1314525, 5.15, 0.000, 0.419613, 0.9348971),
    q1 = c(1.911892, 0.3633509, 5.26, 0.000, 1.199737, 2.624047),
    q2 = c(0.750889, 0.1414085, 5.31, 0.000, 0.4737334, 1.028045),
    q4 = c(0.9846883, 0.1860968, 5.29, 0.000, 0.6199454, 1.349431),
    q6 = c(1.369119, 0.3249596, 4.21, 0.000, 0.7322101, 2.006028),
    q5 = c(1.439631, 0.4426227, 3.25, 0.001, 0.5721063, 2.307156),
    q7 = c(0.4823135, 0.1727569, 2.79, 0.005, 0.1437162, 0.8209108)
  )
  exp_b <- list(
    q8 = c(-1.594747, 0.1918747, -8.31, 0.000, -1.970815, -1.21868),
    q3 = c(-1.508912, 0.2358768, -6.40, 0.000, -1.971222, -1.046602),
    q9 = c(-1.213933, 0.2661804, -4.56, 0.000, -1.735637, -0.6922291),
    q1 = c(-0.3040607, 0.0970816, -3.13, 0.002, -0.4943372, -0.1137842),
    q2 = c(0.1506376, 0.1667842, 0.90, 0.366, -0.1762535, 0.4775287),
    q4 = c(0.5726226, 0.1491574, 3.84, 0.000, 0.2802794, 0.8649659),
    q6 = c(0.7818615, 0.1236333, 6.32, 0.000, 0.5395447, 1.024178),
    q5 = c(1.605677, 0.2144335, 7.49, 0.000, 1.185395, 2.025959),
    q7 = c(3.010922, 0.8924986, 3.37, 0.001, 1.261656, 4.760187)
  )
  for (nm in names(exp_a)) {
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_a[[nm]], tol = 6e-3, label = paste0(nm, ":a"))
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), exp_b[[nm]], tol = 1e-2, label = paste0(nm, ":b"))
  }

  tcc_y <- manual_num_vec(res, "TCC_YVALS")
  expect_equal(length(tcc_y), 3L)
  expect_true(all(abs(sort(tcc_y) - c(2.21, 4.84, 7.43)) <= 0.03))

  expect_manual_plot_saved(res, "ex1_icc_q7.svg")
  expect_manual_plot_saved(res, "ex1_tcc.svg")
})
