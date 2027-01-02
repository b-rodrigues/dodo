# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtreg postestimation
# https://www.stata.com/manuals/xtxtregpostestimation.pdf
#
# Special postestimation commands:
#   - xttest0 (Breusch-Pagan LM test for random effects; stores r(lm), r(df), r(p))
#   - estat mundlak (Mundlak specification test after re/cre/fe, not with absorb(),
#     vce(hc2), vce(hc3), or vce(dkraay hacspec); options reps(#), rseed(#) for
#     vce(bootstrap); stores r(chi2_mundlak), r(df_mundlak), r(p_mundlak),
#     r(N_reps), r(N_clust), r(rngstate), r(clustvar))
#   - predict statistics:
#       FE: xb (default), stdp, ue, xbu*, u*, xbd*, d*, e*
#       RE/CRE: xb (default), stdp, ue, xbu*, u*, e*
#       PA: mu (default), rate, xb, stdp, score, nooffset
#
# Worked examples in Remarks and examples (all use nlswork.dta):
#   Example 1: Lagrange multiplier test for random effects (xttest0)
#   Example 2: Hausman specification test (hausman . random_effects) +
#              Technical note (within/between decomposition & hausman . new_random_effects)
#   Example 3: Mundlak specification test with cluster-robust SEs (estat mundlak)
#
# No graphs appear in this manual entry.

test_that("xtreg postestimation: manual example 1 Breusch-Pagan LM test (xttest0)", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, re theta",
      'display "===XTTEST0_START==="',
      "xttest0",
      'display "R_LM=" r(lm)',
      'display "R_DF=" r(df)',
      'display "R_P=" r(p)',
      'display "===XTTEST0_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "===XTTEST0_START===", "===XTTEST0_END===")
  expect_manual_output_match(sec, "Breusch and Pagan Lagrangian multiplier test for random effects")
  expect_manual_output_match(sec, "ln_wage\\[idcode,t\\]\\s*=\\s*Xb \\+ u\\[idcode\\] \\+ e\\[idcode,t\\]")
  expect_manual_row_approx(sec, "^\\s*ln_wage\\s+", c(0.2283326, 0.4778416), tol = 1e-5, label = "xttest0 ln_wage")
  expect_manual_row_approx(sec, "^\\s*e\\s+", c(0.0845002, 0.2906892), tol = 1e-5, label = "xttest0 e")
  expect_manual_row_approx(sec, "^\\s*u\\s+", c(0.0665151, 0.2579053), tol = 1e-5, label = "xttest0 u")
  expect_manual_output_match(sec, "Test:\\s*Var\\(u\\)\\s*=\\s*0")
  expect_manual_output_match(sec, "chibar2\\(01\\)\\s*=\\s*14779\\.98")
  expect_manual_output_match(sec, "Prob > chibar2\\s*=\\s*0\\.0000")

  expect_manual_num_approx(sec, "R_LM", 14779.98, tol = 0.05)
  expect_manual_num_approx(sec, "R_DF", 1, tol = 0)
  expect_manual_num_approx(sec, "R_P", 0.0000, tol = 1e-4)
})

test_that("xtreg postestimation: manual example 2 Hausman specification test", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, re",
      "estimates store random_effects",
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, fe",
      'display "===HAUS_START==="',
      "hausman . random_effects",
      'display "R_CHI2=" r(chi2)',
      'display "R_DF=" r(df)',
      'display "R_P=" r(p)',
      'display "===HAUS_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  h <- manual_section(res, "===HAUS_START===", "===HAUS_END===")
  tol_h <- c(1e-5, 1e-5, 1e-5, 1e-5)
  tol_hs <- c(1e-6, 1e-6, 1e-7, 1e-6)
  expect_manual_row_approx(h, "^\\s*age\\s+", c(0.0359987, 0.0368059, -0.0008073, 0.0013177), tol = tol_h, label = "hausman age")
  expect_manual_row_approx(h, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, -0.0007133, -9.68e-06, 0.0000184), tol = tol_hs, label = "hausman c.age#c.age")
  expect_manual_row_approx(h, "^\\s*ttl_exp\\s+", c(0.0334668, 0.0290208, 0.0044459, 0.001711), tol = tol_h, label = "hausman ttl_exp")
  expect_manual_row_approx(h, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0003049, -0.0000886, 0.000053), tol = tol_hs, label = "hausman c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(h, "^\\s*tenure\\s+", c(0.0357539, 0.0392519, -0.003498, 0.0005797), tol = tol_h, label = "hausman tenure")
  expect_manual_row_approx(h, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, -0.0020035, 0.0000334, 0.0000373), tol = tol_hs, label = "hausman c.tenure#c.tenure")
  expect_manual_row_approx(h, "^\\s*not_smsa\\s+", c(-0.0890108, -0.1308252, 0.0418144, 0.0062745), tol = tol_h, label = "hausman not_smsa")
  expect_manual_row_approx(h, "^\\s*south\\s+", c(-0.0606309, -0.0868922, 0.0262613, 0.0081345), tol = tol_h, label = "hausman south")
  expect_manual_output_no_match(h, "^\\s*(?:grade|Black|2\\.race)\\s+")

  expect_manual_output_match(h, "b = Consistent under H0 and Ha; obtained from xtreg\\.")
  expect_manual_output_match(h, "B = Inconsistent under Ha, efficient under H0; obtained from xtreg\\.")
  expect_manual_output_match(h, "chi2\\(8\\)\\s*=\\s*\\(b-B\\)'\\[\\(V_b-V_B\\)\\^\\(-1\\)\\]\\(b-B\\)")
  expect_manual_output_match(h, "^\\s*=\\s*149\\.43\\s*$")
  expect_manual_output_match(h, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_num_approx(h, "R_CHI2", 149.43, tol = 1e-2)
  expect_manual_num_approx(h, "R_DF", 8, tol = 0)
  expect_manual_num_approx(h, "R_P", 0.0000, tol = 1e-4)
})

test_that("xtreg postestimation: manual example 2 technical note within/between decomposition", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'display "===GEN_START==="',
      "egen avgnsmsa = mean(not_smsa), by(id)",
      "generate devnsma = not_smsa -avgnsmsa",
      "egen avgsouth = mean(south), by(id)",
      "generate devsouth = south - avgsouth",
      'display "===GEN_END==="',
      'display "===RE_NEW_START==="',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race avgnsm devnsm avgsou devsou",
      'display "===RE_NEW_END==="',
      "estimates store new_random_effects",
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race avgnsm devnsm avgsou devsou, fe",
      'display "===HAUS2_START==="',
      "hausman . new_random_effects",
      'display "R2_CHI2=" r(chi2)',
      'display "R2_DF=" r(df)',
      'display "R2_P=" r(p)',
      'display "===HAUS2_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  gen <- manual_section(res, "===GEN_START===", "===GEN_END===")
  expect_identical(length(grep("\\(8 missing values generated\\)", gen$lines)), 2L, info = gen$output)

  re_new <- manual_section(res, "===RE_NEW_START===", "===RE_NEW_END===")
  expect_manual_output_match(re_new, "Random-effects GLS regression")
  expect_manual_output_match(re_new, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(re_new, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(re_new, "Within\\s*=\\s*0\\.1723")
  expect_manual_output_match(re_new, "Between\\s*=\\s*0\\.4809")
  expect_manual_output_match(re_new, "Overall\\s*=\\s*0\\.3737")
  expect_manual_output_match(re_new, "Wald chi2\\(12\\)\\s*=\\s*9319\\.56")
  expect_manual_output_match(re_new, "corr\\(u_i, X\\)\\s*=\\s*0 \\(assumed\\)")
  expect_manual_output_match(re_new, "Prob > chi2\\s*=\\s*0\\.0000")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(re_new, "^\\s*grade\\s+", c(0.0631716, 0.0017903, 35.29, 0.000, 0.0596627, 0.0666805), tol = tol_std, label = "re_new grade")
  expect_manual_row_approx(re_new, "^\\s*age\\s+", c(0.0375196, 0.0031186, 12.03, 0.000, 0.0314072, 0.043632), tol = tol_std, label = "re_new age")
  expect_manual_row_approx(re_new, "^\\s*c\\.age#c\\.age\\s+", c(-0.0007248, 0.00005, -14.50, 0.000, -0.0008228, -0.0006269), tol = tol_sm, label = "re_new c.age#c.age")
  expect_manual_row_approx(re_new, "^\\s*ttl_exp\\s+", c(0.0286543, 0.0024207, 11.84, 0.000, 0.0239098, 0.0333989), tol = tol_std, label = "re_new ttl_exp")
  expect_manual_row_approx(re_new, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0003222, 0.0001162, 2.77, 0.006, 0.0000945, 0.0005499), tol = tol_sm, label = "re_new c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(re_new, "^\\s*tenure\\s+", c(0.0394423, 0.001754, 22.49, 0.000, 0.0360044, 0.0428801), tol = tol_std, label = "re_new tenure")
  expect_manual_row_approx(re_new, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0020081, 0.0001192, -16.85, 0.000, -0.0022417, -0.0017746), tol = tol_sm, label = "re_new c.tenure#c.tenure")
  expect_manual_row_approx(re_new, "^\\s*Black\\s+", c(-0.0545936, 0.0102101, -5.35, 0.000, -0.074605, -0.0345821), tol = tol_std, label = "re_new 2.race")
  expect_manual_row_approx(re_new, "^\\s*avgnsmsa\\s+", c(-0.1833237, 0.0109339, -16.77, 0.000, -0.2047537, -0.1618937), tol = tol_std, label = "re_new avgnsmsa")
  expect_manual_row_approx(re_new, "^\\s*devnsma\\s+", c(-0.0887596, 0.0095071, -9.34, 0.000, -0.1073931, -0.070126), tol = tol_std, label = "re_new devnsma")
  expect_manual_row_approx(re_new, "^\\s*avgsouth\\s+", c(-0.1011235, 0.0098789, -10.24, 0.000, -0.1204858, -0.0817611), tol = tol_std, label = "re_new avgsouth")
  expect_manual_row_approx(re_new, "^\\s*devsouth\\s+", c(-0.0598538, 0.0109054, -5.49, 0.000, -0.081228, -0.0384797), tol = tol_std, label = "re_new devsouth")
  expect_manual_row_approx(re_new, "^\\s*_cons\\s+", c(0.2682987, 0.0495778, 5.41, 0.000, 0.171128, 0.3654694), tol = tol_std, label = "re_new _cons")
  expect_manual_row_approx(re_new, "^\\s*sigma_u\\s+", 0.2579182, tol = 1e-5, label = "re_new sigma_u")
  expect_manual_row_approx(re_new, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "re_new sigma_e")
  expect_manual_row_approx(re_new, "^\\s*rho\\s+", 0.44047745, tol = 1e-5, label = "re_new rho")

  h2 <- manual_section(res, "===HAUS2_START===", "===HAUS2_END===")
  tol_h <- c(1e-5, 1e-5, 1e-5, 1e-5)
  tol_hs <- c(1e-6, 1e-6, 1e-7, 1e-6)
  expect_manual_row_approx(h2, "^\\s*age\\s+", c(0.0359987, 0.0375196, -0.0015209, 0.0013198), tol = tol_h, label = "hausman2 age")
  expect_manual_row_approx(h2, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, -0.0007248, 1.84e-06, 0.0000184), tol = tol_hs, label = "hausman2 c.age#c.age")
  expect_manual_row_approx(h2, "^\\s*ttl_exp\\s+", c(0.0334668, 0.0286543, 0.0048124, 0.0017127), tol = tol_h, label = "hausman2 ttl_exp")
  expect_manual_row_approx(h2, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0003222, -0.0001059, 0.0000531), tol = tol_hs, label = "hausman2 c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(h2, "^\\s*tenure\\s+", c(0.0357539, 0.0394423, -0.0036884, 0.0005839), tol = tol_h, label = "hausman2 tenure")
  expect_manual_row_approx(h2, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, -0.0020081, 0.000038, 0.0000377), tol = tol_hs, label = "hausman2 c.tenure#c.tenure")
  expect_manual_row_approx(h2, "^\\s*devnsma\\s+", c(-0.0890108, -0.0887596, -0.0002512, 0.000683), tol = tol_h, label = "hausman2 devnsma")
  expect_manual_row_approx(h2, "^\\s*devsouth\\s+", c(-0.0606309, -0.0598538, -0.0007771, 0.0007618), tol = tol_h, label = "hausman2 devsouth")
  expect_manual_output_match(h2, "^\\s*=\\s*92\\.52\\s*$")
  expect_manual_output_match(h2, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_num_approx(h2, "R2_CHI2", 92.52, tol = 1e-2)
  expect_manual_num_approx(h2, "R2_DF", 8, tol = 0)
  expect_manual_num_approx(h2, "R2_P", 0.0000, tol = 1e-4)
})

test_that("xtreg postestimation: manual example 3 cluster-robust Mundlak specification test", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, re vce(cluster idcode)",
      'display "===MUND_START==="',
      "estat mundlak",
      'display "R_CHI2=" r(chi2_mundlak)',
      'display "R_DF=" r(df_mundlak)',
      'display "R_P=" r(p_mundlak)',
      'display "R_NCLUST=" r(N_clust)',
      'display "R_CLUSTVAR=" r(clustvar)',
      'display "===MUND_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  m <- manual_section(res, "===MUND_START===", "===MUND_END===")
  expect_manual_output_match(m, "Mundlak specification test")
  expect_manual_output_match(m, "H0: Covariates are uncorrelated with unobserved panel-level effects")
  expect_manual_output_match(m, "chi2\\(8\\)\\s*=\\s*123\\.10")
  expect_manual_output_match(m, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(m, "Notes: Fixed effects and correlated random effects are")
  expect_manual_output_match(m, "consistent under H0 and Ha\\.")
  expect_manual_output_match(m, "Random effects are efficient under H0\\.")

  expect_manual_num_approx(m, "R_CHI2", 123.10, tol = 1e-2)
  expect_manual_num_approx(m, "R_DF", 8, tol = 0)
  expect_manual_num_approx(m, "R_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(m, "R_NCLUST", 4697, tol = 0)
  expect_identical(manual_tag(m, "R_CLUSTVAR"), "idcode")
})
