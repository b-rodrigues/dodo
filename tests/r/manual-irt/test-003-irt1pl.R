# Stata 19 Item Response Theory Reference Manual — irt 1pl
# https://www.stata.com/manuals/irtirt1pl.pdf
#
# Example 1: Fitting a 1PL model on masc1.dta (full parameter table,
#   estat report byparm sort(b), irtgraph icc, irtgraph tcc, stored results,
#   noestimate/from(b), and estmetric).

test_that("IRT manual 003 irt 1pl: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "list in 1/5",
      "irt 1pl q1-q9",
      'display "E_N=" %16.12g e(N)',
      'display "E_K=" %16.12g e(k)',
      'display "E_K_EQ=" %16.12g e(k_eq)',
      'display "E_K_DV=" %16.12g e(k_dv)',
      'display "E_IRT_K_EQ=" %16.12g e(irt_k_eq)',
      'display "E_K_ITEMS1=" %16.12g e(k_items1)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_N_QUAD=" %16.12g e(n_quad)',
      'display "E_RANK=" %16.12g e(rank)',
      'display "E_CONVERGED=" %16.12g e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_MODEL1=" e(model1)',
      'display "E_INTMETHOD=" e(intmethod)',
      'display "E_VCE=" e(vce)',
      'display "E_ITEMS1=" e(items1)',
      "matrix list r(table)",
      "matrix list e(b)",
      'display "ESTMETRIC_BEGIN"',
      "irt, estmetric",
      'display "ESTMETRIC_END"',
      "estat report, byparm sort(b)",
      "irtgraph icc, blocation xlabel(, alt)",
      'graph export "ex1_icc.svg", replace',
      "irtgraph tcc, thetalines(-1.96 0 1.96)",
      'graph export "ex1_tcc.svg", replace',
      'display "TCC_YVALS=" r(yvals)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Fitting fixed-effects model:")
  expect_manual_output_match(res, "Fitting full model:")
  expect_manual_output_match(res, "One-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-4142\\.3516")

  # Full 1PL table (discrimination + 9 difficulties)
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.852123, 0.0458445, 18.59, 0.000, 0.7622695, 0.9419765), tol = 1e-3, label = "Discrim")
  expected_diffs <- list(
    q8 = c(-2.413443, 0.1691832, -14.27, 0.000, -2.745036, -2.08185),
    q3 = c(-1.817693, 0.1399523, -12.99, 0.000, -2.091994, -1.543391),
    q9 = c(-1.193206, 0.1162054, -10.27, 0.000, -1.420965, -0.965448),
    q1 = c(-0.7071339, 0.1034574, -6.84, 0.000, -0.9099066, -0.5043612),
    q2 = c(-0.1222008, 0.0963349, -1.27, 0.205, -0.3110138, 0.0666122),
    q4 = c(0.3209596, 0.0976599, 3.29, 0.001, 0.1295498, 0.5123695),
    q6 = c(0.6930617, 0.1031842, 6.72, 0.000, 0.4908243, 0.8952991),
    q7 = c(1.325001, 0.1205805, 10.99, 0.000, 1.088668, 1.561335),
    q5 = c(1.652719, 0.1329494, 12.43, 0.000, 1.392144, 1.913295)
  )
  for (nm in names(expected_diffs)) {
    expect_manual_row_approx(res, paste0("^\\s*", nm, "\\s+"), expected_diffs[[nm]], tol = 2e-3, label = nm)
  }

  # Stored results
  expect_manual_num_approx(res, "E_N", 800, tol = 0)
  expect_manual_num_approx(res, "E_K_DV", 9, tol = 0)
  expect_manual_num_approx(res, "E_IRT_K_EQ", 1, tol = 0)
  expect_manual_num_approx(res, "E_K_ITEMS1", 9, tol = 0)
  expect_manual_num_approx(res, "E_LL", -4142.3516, tol = 1e-3)
  expect_manual_num_approx(res, "E_N_QUAD", 7, tol = 0)
  expect_manual_num_approx(res, "E_RANK", 10, tol = 0)
  expect_manual_num_approx(res, "E_CONVERGED", 1, tol = 0)
  expect_equal(manual_tag(res, "E_CMD"), "gsem")
  expect_equal(manual_tag(res, "E_CMD2"), "irt")
  expect_equal(manual_tag(res, "E_MODEL1"), "1pl")
  expect_equal(manual_tag(res, "E_INTMETHOD"), "mvaghermite")
  expect_equal(manual_tag(res, "E_VCE"), "oim")

  # estmetric replays slope-intercept parameterization (beta_i = -a * b_i)
  em <- manual_section(res, "ESTMETRIC_BEGIN", "ESTMETRIC_END")
  expect_manual_row_approx(em, "^\\s*Theta\\s+", c(0.852123, 0.0458445), tol = 1e-3)
  expect_manual_row_approx(em, "^\\s*_cons\\s+", c(0.852123 * 0.7071339), tol = 2e-3)

  # TCC yvals at -1.96, 0, 1.96 -> 2.16, 4.85, 7.38
  tcc_y <- manual_num_vec(res, "TCC_YVALS")
  expect_equal(length(tcc_y), 3L)
  expect_true(all(abs(sort(tcc_y) - c(2.16, 4.85, 7.38)) <= 0.03),
              info = paste("Unexpected 1PL TCC yvals:", paste(tcc_y, collapse = " ")))

  expect_manual_plot_saved(res, "ex1_icc.svg")
  expect_manual_plot_saved(res, "ex1_tcc.svg")
  expect_manual_plots_distinct(res, c("ex1_icc.svg", "ex1_tcc.svg"))
})

test_that("IRT manual 003 irt 1pl: noestimate and from(b) starting value workflow", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 1pl q1-q9, noestimate",
      "matrix b = e(b)",
      'display "COLS=" %16.12g colsof(b)',
      "irt 1pl q1-q9, from(b)",
      'display "LL_FROM=" %16.12g e(ll)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL_FROM", -4142.3516, tol = 1e-3)
  expect_true(manual_num(res, "COLS") >= 10)
})
