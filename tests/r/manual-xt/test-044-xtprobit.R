# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtprobit
# https://www.stata.com/manuals/xtxtprobit.pdf
#
# Worked examples:
#   Example 1: Random-effects model + technical note quadchk (mvaghermite and ghermite) (union)
#   Example 2: Equal-correlation population-averaged model (union)
#   Example 3: Population-averaged model with robust VCE (union)
#   Example 4: Random-effects model with stable quadrature + quadchk (chicken)

test_that("xtprobit: manual example 1 RE model and quadrature checks", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "EX1_RE"',
      "xtprobit union age grade i.not_smsa south##c.year",
      'display "EX1_RE_N=" e(N)',
      'display "EX1_RE_NG=" e(N_g)',
      'display "EX1_RE_GMIN=" e(g_min)',
      'display "EX1_RE_GAVG=" e(g_avg)',
      'display "EX1_RE_GMAX=" e(g_max)',
      'display "EX1_RE_DFM=" e(df_m)',
      'display "EX1_RE_LL=" e(ll)',
      'display "EX1_RE_LLC=" e(ll_c)',
      'display "EX1_RE_CHI2=" e(chi2)',
      'display "EX1_RE_CHI2C=" e(chi2_c)',
      'display "EX1_RE_SIGMAU=" e(sigma_u)',
      'display "EX1_RE_RHO=" e(rho)',
      'display "EX1_RE_NQUAD=" e(n_quad)',
      'display "EX1_RE_CMD=" e(cmd)',
      'display "EX1_RE_MODEL=" e(model)',
      'display "EX1_RE_INTM=" e(intmethod)',
      'display "EX1_Q1"',
      "quadchk, nooutput",
      'display "EX1_GH"',
      "xtprobit union age grade i.not_smsa south##c.year, intmethod(ghermite)",
      'display "EX1_GH_LL=" e(ll)',
      'display "EX1_GH_CHI2=" e(chi2)',
      'display "EX1_GH_CHI2C=" e(chi2_c)',
      'display "EX1_GH_SIGMAU=" e(sigma_u)',
      'display "EX1_GH_RHO=" e(rho)',
      'display "EX1_GH_INTM=" e(intmethod)',
      'display "EX1_Q2"',
      "quadchk, nooutput",
      'display "EX1_END"'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_re <- manual_section(res, "EX1_RE", "EX1_Q1")
  expect_manual_output_match(sec_re, "Random-effects probit regression")
  expect_manual_output_match(sec_re, "Group variable:\\s*idcode")
  expect_manual_output_match(sec_re, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(sec_re, "Integration method:\\s*mvaghermite")
  expect_manual_row_approx(sec_re, "Integration pts\\.\\s*=\\s*", 12, tol = 1e-6)
  expect_manual_row_approx(sec_re, "Number of obs\\s*=\\s*", 26200, tol = 1e-6)
  expect_manual_row_approx(sec_re, "Number of groups\\s*=\\s*", 4434, tol = 1e-6)
  expect_manual_row_approx(sec_re, "\\bmin\\s*=\\s*", 1, tol = 1e-6)
  expect_manual_row_approx(sec_re, "\\bavg\\s*=\\s*", 5.9, tol = 0.05)
  expect_manual_row_approx(sec_re, "\\bmax\\s*=\\s*", 12, tol = 1e-6)
  expect_manual_row_approx(sec_re, "Wald chi2\\(6\\)\\s*=\\s*", 220.91, tol = 1e-2)
  expect_manual_row_approx(sec_re, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec_re, "Log likelihood\\s*=\\s*", -10552.225, tol = 1e-2)
  expect_manual_row_approx(
    sec_re, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0082967, 0.0084599, 0.98, 0.327, -0.0082843, 0.0248778),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0482731, 0.0099469, 4.85, 0.000, 0.0287776, 0.0677686),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*1\\.not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.139657, 0.0460548, -3.03, 0.002, -0.2299227, -0.0493913),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-1.584394, 0.358473, -4.42, 0.000, -2.286989, -0.8818002),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.0039854, 0.0088399, -0.45, 0.652, -0.0213113, 0.0133406),
    tol = 1e-3
  )
  expect_manual_output_match(sec_re, "south#c\\.year")
  expect_manual_row_approx(
    sec_re, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(0.0134017, 0.0044622, 3.00, 0.003, 0.0046559, 0.0221475),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-1.668202, 0.4751819, -3.51, 0.000, -2.599542, -0.7368628),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*/lnsig2u\\s*(?:[|│]\\s*)?",
    c(0.6103616, 0.0458783, 0.5204418, 0.7002814),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*sigma_u\\s*(?:[|│]\\s*)?",
    c(1.35687, 0.0311255, 1.297217, 1.419267),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*rho\\s*(?:[|│]\\s*)?",
    c(0.6480233, 0.0104643, 0.6272511, 0.6682502),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(5984.32, 0.000),
    tol = 1e-2
  )
  expect_manual_num_approx(sec_re, "EX1_RE_N", 26200, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_NG", 4434, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_GMIN", 1, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_GAVG", 26200 / 4434, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_GMAX", 12, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_DFM", 6, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_LL", -10552.225, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_LLC", -13544.385, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_CHI2", 220.91, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_CHI2C", 5984.32, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_SIGMAU", 1.35687, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_RHO", 0.6480233, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_NQUAD", 12, tol = 1e-6)
  expect_identical(manual_tag(sec_re, "EX1_RE_CMD"), "xtprobit")
  expect_identical(manual_tag(sec_re, "EX1_RE_MODEL"), "re")
  expect_identical(manual_tag(sec_re, "EX1_RE_INTM"), "mvaghermite")

  sec_q1 <- manual_section(res, "EX1_Q1", "EX1_GH")
  expect_manual_output_match(sec_q1, "Quadrature check")
  expect_manual_row_approx(
    sec_q1, "^\\s*Log\\s*(?:[|│]\\s*)?",
    c(-10552.225, -10554.496, -10552.399),
    tol = 1e-2
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.00829671, 0.00828745, 0.00831488),
    tol = 1e-4, occurrence = 1, label = "age"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.0482731, 0.04860277, 0.04826287),
    tol = 1e-4, occurrence = 2, label = "grade"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-0.13965702, -0.14057441, -0.13953521),
    tol = 1e-4, occurrence = 3, label = "1.not_smsa"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-1.5843944, -1.5909857, -1.5843375),
    tol = 1e-3, occurrence = 4, label = "1.south"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-0.00398535, -0.00397811, -0.00400181),
    tol = 1e-4, occurrence = 5, label = "year"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.01340169, 0.01344457, 0.01340388),
    tol = 1e-4, occurrence = 6, label = "1.south#c.year"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-1.6682022, -1.6757524, -1.6665327),
    tol = 1e-3, occurrence = 7, label = "_cons"
  )
  expect_manual_row_approx(
    sec_q1, "^\\s*/:\\s*(?:[|│]\\s*)?",
    c(0.61036163, 0.61780789, 0.60974814),
    tol = 1e-4, label = "lnsig2u"
  )

  sec_gh <- manual_section(res, "EX1_GH", "EX1_Q2")
  expect_manual_output_match(sec_gh, "Integration method:\\s*ghermite")
  expect_manual_row_approx(sec_gh, "Wald chi2\\(6\\)\\s*=\\s*", 218.99, tol = 1e-2)
  expect_manual_row_approx(sec_gh, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec_gh, "Log likelihood\\s*=\\s*", -10560.876, tol = 1e-2)
  expect_manual_row_approx(
    sec_gh, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0093488, 0.0083385, 1.12, 0.262, -0.0069945, 0.025692),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0488014, 0.0101168, 4.82, 0.000, 0.0289728, 0.06863),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*1\\.not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.1364862, 0.0462831, -2.95, 0.003, -0.2271995, -0.045773),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-1.592711, 0.3576715, -4.45, 0.000, -2.293734, -0.8916877),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.0053723, 0.0087219, -0.62, 0.538, -0.0224668, 0.0117223),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(0.0136764, 0.0044532, 3.07, 0.002, 0.0049482, 0.0224046),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-1.575539, 0.4639881, -3.40, 0.001, -2.484939, -0.6661388),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*/lnsig2u\\s*(?:[|│]\\s*)?",
    c(0.5615976, 0.0432021, 0.476923, 0.6462722),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*sigma_u\\s*(?:[|│]\\s*)?",
    c(1.324187, 0.0286038, 1.269295, 1.381453),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "^\\s*rho\\s*(?:[|│]\\s*)?",
    c(0.6368221, 0.0099918, 0.617021, 0.6561699),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_gh, "LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(5967.02, 0.000),
    tol = 1e-2
  )
  expect_manual_num_approx(sec_gh, "EX1_GH_LL", -10560.876, tol = 1e-2)
  expect_manual_num_approx(sec_gh, "EX1_GH_CHI2", 218.99, tol = 1e-2)
  expect_manual_num_approx(sec_gh, "EX1_GH_CHI2C", 5967.02, tol = 1e-2)
  expect_manual_num_approx(sec_gh, "EX1_GH_SIGMAU", 1.324187, tol = 1e-4)
  expect_manual_num_approx(sec_gh, "EX1_GH_RHO", 0.6368221, tol = 1e-4)
  expect_identical(manual_tag(sec_gh, "EX1_GH_INTM"), "ghermite")

  sec_q2 <- manual_section(res, "EX1_Q2", "EX1_END")
  expect_manual_output_match(sec_q2, "Quadrature check")
  expect_manual_row_approx(
    sec_q2, "^\\s*Log\\s*(?:[|│]\\s*)?",
    c(-10560.876, -10574.239, -10555.792),
    tol = 1e-2
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.00934876, 0.01264615, 0.00731888),
    tol = 1e-4, occurrence = 1, label = "age"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.04880139, 0.05710089, 0.04432417),
    tol = 1e-4, occurrence = 2, label = "grade"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-0.13648624, -0.13327724, -0.14094541),
    tol = 1e-4, occurrence = 3, label = "1.not_smsa"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-1.592711, -1.5275627, -1.6059143),
    tol = 1e-3, occurrence = 4, label = "1.south"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-0.00537226, -0.00867673, -0.00307042),
    tol = 1e-4, occurrence = 5, label = "year"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(0.01367641, 0.01278071, 0.01369009),
    tol = 1e-4, occurrence = 6, label = "1.south#c.year"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*union:\\s*(?:[|│]\\s*)?",
    c(-1.5755388, -1.4888646, -1.6505526),
    tol = 1e-3, occurrence = 7, label = "_cons"
  )
  expect_manual_row_approx(
    sec_q2, "^\\s*/:\\s*(?:[|│]\\s*)?",
    c(0.56159763, 0.49290978, 0.58068904),
    tol = 1e-4, label = "lnsig2u"
  )
})

test_that("xtprobit: manual examples 2 and 3 PA conventional and robust models", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "EX2_PA"',
      "xtprobit union age grade i.not_smsa south##c.year, pa",
      'display "EX2_PA_N=" e(N)',
      'display "EX2_PA_NG=" e(N_g)',
      'display "EX2_PA_CHI2=" e(chi2)',
      'display "EX2_PA_CMD=" e(cmd)',
      'display "EX2_PA_CMD2=" e(cmd2)',
      'display "EX2_PA_MODEL=" e(model)',
      'display "EX2_PA_FAM=" e(family)',
      'display "EX2_PA_LINK=" e(link)',
      'display "EX2_PA_CORR=" e(corr)',
      'display "EX3_PAR"',
      "xtprobit union age grade i.not_smsa south##c.year, pa vce(robust) nolog",
      'display "EX3_PAR_CHI2=" e(chi2)',
      'display "EX3_PAR_VCE=" e(vce)',
      'display "EX3_END"'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_pa <- manual_section(res, "EX2_PA", "EX3_PAR")
  expect_manual_output_match(sec_pa, "GEE population-averaged model")
  expect_manual_output_match(sec_pa, "Group variable:\\s*idcode")
  expect_manual_output_match(sec_pa, "Family:\\s*Binomial")
  expect_manual_output_match(sec_pa, "Link:\\s*Probit")
  expect_manual_output_match(sec_pa, "Correlation:\\s*exchangeable")
  expect_manual_output_match(sec_pa, "Scale parameter\\s*=\\s*1")
  expect_manual_row_approx(sec_pa, "Number of obs\\s*=\\s*", 26200, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "Number of groups\\s*=\\s*", 4434, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "Wald chi2\\(6\\)\\s*=\\s*", 242.57, tol = 1e-2)
  expect_manual_row_approx(sec_pa, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(
    sec_pa, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0089699, 0.0053208, 1.69, 0.092, -0.0014586, 0.0193985),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0333174, 0.0062352, 5.34, 0.000, 0.0210966, 0.0455382),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*1\\.not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.0715717, 0.027543, -2.60, 0.009, -0.1255551, -0.0175884),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-1.017368, 0.207931, -4.89, 0.000, -1.424905, -0.6098308),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.0062708, 0.0055314, -1.13, 0.257, -0.0171122, 0.0045706),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(0.0086294, 0.00258, 3.34, 0.001, 0.0035727, 0.013686),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-0.8670997, 0.294771, -2.94, 0.003, -1.44484, -0.2893592),
    tol = 1e-3
  )
  expect_manual_num_approx(sec_pa, "EX2_PA_N", 26200, tol = 1e-6)
  expect_manual_num_approx(sec_pa, "EX2_PA_NG", 4434, tol = 1e-6)
  expect_manual_num_approx(sec_pa, "EX2_PA_CHI2", 242.57, tol = 1e-2)
  expect_identical(manual_tag(sec_pa, "EX2_PA_CMD"), "xtgee")
  expect_identical(manual_tag(sec_pa, "EX2_PA_CMD2"), "xtprobit")
  expect_identical(manual_tag(sec_pa, "EX2_PA_MODEL"), "pa")
  expect_identical(manual_tag(sec_pa, "EX2_PA_FAM"), "binomial")
  expect_identical(manual_tag(sec_pa, "EX2_PA_LINK"), "probit")
  expect_identical(manual_tag(sec_pa, "EX2_PA_CORR"), "exchangeable")

  sec_par <- manual_section(res, "EX3_PAR", "EX3_END")
  expect_manual_output_match(sec_par, "GEE population-averaged model")
  expect_manual_row_approx(sec_par, "Wald chi2\\(6\\)\\s*=\\s*", 156.33, tol = 1e-2)
  expect_manual_row_approx(sec_par, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_output_match(sec_par, "Std\\. err\\. adjusted for clustering on idcode")
  expect_manual_output_match(sec_par, "Semirobust")
  expect_manual_row_approx(
    sec_par, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0089699, 0.0051169, 1.75, 0.080, -0.001059, 0.0189988),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0333174, 0.0076425, 4.36, 0.000, 0.0183383, 0.0482965),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*1\\.not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.0715717, 0.0348659, -2.05, 0.040, -0.1399076, -0.0032359),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-1.017368, 0.3026981, -3.36, 0.001, -1.610645, -0.4240906),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.0062708, 0.0055745, -1.12, 0.261, -0.0171965, 0.0046549),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(0.0086294, 0.0037866, 2.28, 0.023, 0.0012078, 0.0160509),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_par, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-0.8670997, 0.3243959, -2.67, 0.008, -1.502904, -0.2312955),
    tol = 1e-3
  )
  expect_manual_num_approx(sec_par, "EX3_PAR_CHI2", 156.33, tol = 1e-2)
  expect_identical(manual_tag(sec_par, "EX3_PAR_VCE"), "robust")
})

test_that("xtprobit: manual example 4 RE model with stable quadrature", {
  res <- run_manual_example(
    c(
      'use "chicken.dta", clear',
      'display "EX4_RE"',
      "xtprobit complain age grade south tenure gender race income genderm burger chicken, nolog",
      'display "EX4_N=" e(N)',
      'display "EX4_NG=" e(N_g)',
      'display "EX4_GMIN=" e(g_min)',
      'display "EX4_GAVG=" e(g_avg)',
      'display "EX4_GMAX=" e(g_max)',
      'display "EX4_DFM=" e(df_m)',
      'display "EX4_LL=" e(ll)',
      'display "EX4_CHI2=" e(chi2)',
      'display "EX4_CHI2C=" e(chi2_c)',
      'display "EX4_SIGMAU=" e(sigma_u)',
      'display "EX4_RHO=" e(rho)',
      'display "EX4_Q"',
      "quadchk, nooutput",
      'display "EX4_END"'
    ),
    data = "chicken"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX4_RE", "EX4_Q")
  expect_manual_output_match(sec, "Random-effects probit regression")
  expect_manual_output_match(sec, "Group variable:\\s*restaurant")
  expect_manual_output_match(sec, "Integration method:\\s*mvaghermite")
  expect_manual_row_approx(sec, "Integration pts\\.\\s*=\\s*", 12, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of obs\\s*=\\s*", 2763, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of groups\\s*=\\s*", 500, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmin\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bavg\\s*=\\s*", 5.5, tol = 0.05)
  expect_manual_row_approx(sec, "\\bmax\\s*=\\s*", 8, tol = 1e-6)
  expect_manual_row_approx(sec, "Wald chi2\\(10\\)\\s*=\\s*", 126.59, tol = 1e-2)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec, "Log likelihood\\s*=\\s*", -1318.2088, tol = 1e-3)
  expect_manual_row_approx(
    sec, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(-0.0430409, 0.0130211, -3.31, 0.001, -0.0685617, -0.01752),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0330934, 0.0264572, 1.25, 0.211, -0.0187618, 0.0849486),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*south\\s*(?:[|│]\\s*)?",
    c(0.1012, 0.0707196, 1.43, 0.152, -0.037408, 0.2398079),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*tenure\\s*(?:[|│]\\s*)?",
    c(-0.0440079, 0.0987099, -0.45, 0.656, -0.2374758, 0.14946),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*gender\\s*(?:[|│]\\s*)?",
    c(0.3318499, 0.0601382, 5.52, 0.000, 0.2139812, 0.4497185),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*race\\s*(?:[|│]\\s*)?",
    c(0.3417901, 0.0382251, 8.94, 0.000, 0.2668703, 0.4167098),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*income\\s*(?:[|│]\\s*)?",
    c(-0.0022702, 0.0008885, -2.56, 0.011, -0.0040117, -0.0005288),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*genderm\\s*(?:[|│]\\s*)?",
    c(0.0524577, 0.0706585, 0.74, 0.458, -0.0860305, 0.1909459),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*burger\\s*(?:[|│]\\s*)?",
    c(0.0448931, 0.0956151, 0.47, 0.639, -0.1425091, 0.2322953),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*chicken\\s*(?:[|│]\\s*)?",
    c(0.1904714, 0.0953067, 2.00, 0.046, 0.0036737, 0.3772691),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-0.2145311, 0.6240549, -0.34, 0.731, -1.437656, 1.008594),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*/lnsig2u\\s*(?:[|│]\\s*)?",
    c(-1.704494, 0.2502057, -2.194888, -1.214099),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*sigma_u\\s*(?:[|│]\\s*)?",
    c(0.4264557, 0.0533508, 0.333723, 0.5449563),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*rho\\s*(?:[|│]\\s*)?",
    c(0.1538793, 0.0325769, 0.1002105, 0.2289765),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(29.91, 0.000),
    tol = 1e-2
  )
  expect_manual_num_approx(sec, "EX4_N", 2763, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_NG", 500, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_GMIN", 3, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_GAVG", 2763 / 500, tol = 1e-4)
  expect_manual_num_approx(sec, "EX4_GMAX", 8, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_DFM", 10, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_LL", -1318.2088, tol = 1e-3)
  expect_manual_num_approx(sec, "EX4_CHI2", 126.59, tol = 1e-2)
  expect_manual_num_approx(sec, "EX4_CHI2C", 29.91, tol = 1e-2)
  expect_manual_num_approx(sec, "EX4_SIGMAU", 0.4264557, tol = 1e-4)
  expect_manual_num_approx(sec, "EX4_RHO", 0.1538793, tol = 1e-4)

  sec_q <- manual_section(res, "EX4_Q", "EX4_END")
  expect_manual_output_match(sec_q, "Quadrature check")
  expect_manual_row_approx(
    sec_q, "^\\s*Log\\s*(?:[|│]\\s*)?",
    c(-1318.2088, -1318.2088, -1318.2088),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(-0.04304086, -0.04304086, -0.04304086),
    tol = 1e-4, occurrence = 1, label = "age"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.0330934, 0.0330934, 0.0330934),
    tol = 1e-4, occurrence = 2, label = "grade"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.10119998, 0.10119999, 0.10119998),
    tol = 1e-4, occurrence = 3, label = "south"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(-0.04400789, -0.0440079, -0.04400789),
    tol = 1e-4, occurrence = 4, label = "tenure"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.33184986, 0.33184986, 0.33184986),
    tol = 1e-4, occurrence = 5, label = "gender"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.34179006, 0.34179007, 0.34179006),
    tol = 1e-4, occurrence = 6, label = "race"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(-0.00227021, -0.00227021, -0.00227021),
    tol = 1e-4, occurrence = 7, label = "income"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.05245769, 0.05245769, 0.05245769),
    tol = 1e-4, occurrence = 8, label = "genderm"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.04489311, 0.04489311, 0.04489311),
    tol = 1e-4, occurrence = 9, label = "burger"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(0.19047138, 0.19047139, 0.19047138),
    tol = 1e-4, occurrence = 10, label = "chicken"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*complain:\\s*(?:[|│]\\s*)?",
    c(-0.21453112, -0.21453111, -0.21453112),
    tol = 1e-4, occurrence = 11, label = "_cons"
  )
  expect_manual_row_approx(
    sec_q, "^\\s*/:\\s*(?:[|│]\\s*)?",
    c(-1.7044935, -1.7044934, -1.7044935),
    tol = 1e-4, label = "lnsig2u"
  )
})
