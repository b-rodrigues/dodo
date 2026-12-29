# Stata 19 Item Response Theory Reference Manual — irt
# https://www.stata.com/manuals/irtirt.pdf
#
# Example 1: Binary IRT models (masc1.dta: 1PL, estat report, icc, tcc,
#   predict latent, collapse + addplot, estimates store, 2PL, lrtest, iif, tif)
# Example 2: Categorical IRT models (charity.dta: GRM, icc bcc/ccc, tcc, iif, tif)

test_that("IRT manual 001 irt: example 1 binary 1PL and 2PL workflow", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "list in 1/5",
      "irt 1pl q1-q9",
      'display "LL_1PL=" %16.12g e(ll)',
      'display "N_1PL=" %16.12g e(N)',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_MODEL1=" e(model1)',
      "estat report, sort(b) byparm",
      "irtgraph icc, blocation legend(off) xlabel(,alt)",
      'graph export "ex1_icc_1pl.svg", replace',
      'display "TCC_XVALS=" r(xvals)',
      "irtgraph tcc, scorelines(2 7)",
      'graph export "ex1_tcc_1pl.svg", replace',
      'display "TCC_1PL_XVALS=" r(xvals)',
      'display "TCC_1PL_YVALS=" r(yvals)',
      "predict Theta, latent",
      "collapse q*, by(Theta)",
      'irtgraph icc q1, addplot(scatter q1 Theta) title("ICC and empirical proportions for q1")',
      'graph export "ex1_icc_emp_q1.svg", replace',
      "estimates store onep",
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      'display "LL_2PL=" %16.12g e(ll)',
      'display "N_2PL=" %16.12g e(N)',
      "lrtest onep .",
      'display "LR_CHI2=" %16.12g r(chi2)',
      'display "LR_DF=" %16.12g r(df)',
      'display "LR_P=" %16.12g r(p)',
      "irtgraph iif, legend(pos(1) ring(0) region(lcolor(black)))",
      'graph export "ex1_iif_2pl.svg", replace',
      "irtgraph tif, se",
      'graph export "ex1_tif_2pl.svg", replace'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "N_1PL", 800, tol = 0)
  expect_manual_num_approx(res, "LL_1PL", -4142.3516, tol = 1e-3)
  expect_equal(manual_tag(res, "E_CMD"), "gsem")
  expect_equal(manual_tag(res, "E_CMD2"), "irt")
  expect_equal(manual_tag(res, "E_MODEL1"), "1pl")

  expect_manual_output_match(res, "One-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-4142\\.3516")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.852123, 0.0458445, 18.59, 0.000, 0.7622695, 0.9419765), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*q8\\s+", c(-2.413443, 0.1691832, -14.27, 0.000, -2.745036, -2.08185), tol = 2e-3)
  expect_manual_row_approx(res, "^\\s*q5\\s+", c(1.652719, 0.1329494, 12.43, 0.000, 1.392144, 1.913295), tol = 2e-3)

  # TCC scorelines(2 7) -> theta around -2.1 and 1.6
  tcc_x <- manual_num_vec(res, "TCC_1PL_XVALS")
  expect_equal(length(tcc_x), 2L)
  expect_true(all(abs(sort(tcc_x) - c(-2.1, 1.6)) <= 0.1),
              info = paste("Unexpected TCC scorelines xvals:", paste(tcc_x, collapse = " ")))

  # 2PL model and LR test vs 1PL
  expect_manual_num_approx(res, "N_2PL", 800, tol = 0)
  expect_manual_num_approx(res, "LL_2PL", -4118.4697, tol = 1e-3)
  expect_manual_output_match(res, "Two-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_output_match(res, "LR chi2\\(8\\)\\s*=\\s*47\\.76")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "LR_CHI2", 47.76, tol = 0.02)
  expect_manual_num_approx(res, "LR_DF", 8, tol = 0)
  expect_manual_num_approx(res, "LR_P", 0.0, tol = 1e-4)

  # Graph exports
  plots <- c("ex1_icc_1pl.svg", "ex1_tcc_1pl.svg", "ex1_icc_emp_q1.svg", "ex1_iif_2pl.svg", "ex1_tif_2pl.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("IRT manual 001 irt: example 2 categorical GRM workflow", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "list in 1/5, nolabel",
      "irt grm ta1-ta5",
      'display "LL_GRM=" %16.12g e(ll)',
      'display "N_GRM=" %16.12g e(N)',
      "irtgraph icc ta5, blocation legend(pos(11) ring(0) region(lcolor(black)))",
      'graph export "ex2_bcc_ta5.svg", replace',
      'display "BCC_XVALS=" r(xvals)',
      "irtgraph icc ta5, xlabel(-4 -.7 .7 1.85 4)",
      'graph export "ex2_ccc_ta5.svg", replace',
      "irtgraph tcc, thetalines(-3/3)",
      'graph export "ex2_tcc_grm.svg", replace',
      'display "TCC_GRM_YVALS=" r(yvals)',
      "irtgraph iif, legend(pos(11) ring(0) region(lcolor(black)))",
      'graph export "ex2_iif_grm.svg", replace',
      "irtgraph tif, se",
      'graph export "ex2_tif_grm.svg", replace'
    ),
    data = "charity"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "N_GRM", 945, tol = 0)
  expect_manual_num_approx(res, "LL_GRM", -5159.2791, tol = 2e-3)
  expect_manual_output_match(res, "Graded response model\\s+Number of obs\\s*=\\s*945")
  expect_manual_row_approx(res, "^\\s*>=1\\s+", c(-1.540098, 0.1639425, -1.861419, -1.218776), tol = 3e-3)
  expect_manual_row_approx(res, "^\\s*=3\\s+", c(2.074243, 0.1538858, 1.772632, 2.375853), tol = 3e-3)

  bcc_x <- manual_num_vec(res, "BCC_XVALS")
  expect_true(all(abs(sort(bcc_x) - c(-0.8552358, 0.6805315, 2.074243)) <= 0.02),
              info = paste("Unexpected BCC xvals:", paste(bcc_x, collapse = " ")))

  tcc_y <- manual_num_vec(res, "TCC_GRM_YVALS")
  expect_equal(length(tcc_y), 7L)
  expect_true(all(abs(sort(tcc_y) - c(0.607, 1.42, 3.06, 5.35, 7.86, 10.7, 13.0)) <= 0.08),
              info = paste("Unexpected GRM TCC yvals:", paste(tcc_y, collapse = " ")))

  plots <- c("ex2_bcc_ta5.svg", "ex2_ccc_ta5.svg", "ex2_tcc_grm.svg", "ex2_iif_grm.svg", "ex2_tif_grm.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})
