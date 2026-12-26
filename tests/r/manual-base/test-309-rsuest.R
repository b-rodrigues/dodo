# Stata 19 Base Reference Manual — suest
# https://www.stata.com/manuals/rsuest.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 — Hausman/IIA test on sysdsn4.dta (pp. 5–10):
#     use "sysdsn4.dta", clear
#     mlogit insure age male
#     estimates title: All three insurance forms
#     estimates store m1
#     quietly mlogit insure age male if insure != "Uninsure":insure
#     estimates title: insure != "Uninsure":insure
#     estimates store m2
#     quietly mlogit insure age male if insure != "Prepaid":insure
#     estimates title: insure != "Prepaid":insure
#     estimates store m3
#     estimates dir
#     estimates table m1 m2 m3, star stats(N ll) keep(Prepaid: Uninsure:)
#     hausman m2 m1, alleqs constant
#     hausman m3 m1, alleqs constant
#     suest m1 m2, noomitted
#     test [m1_Prepaid = m2_Prepaid], cons
#     suest m1 m3, noomitted
#     test [m1_Uninsure = m3_Uninsure], cons
#     suest m*, noomitted
#     test [m1_Prepaid = m2_Prepaid] , cons notest
#     test [m1_Uninsure = m3_Uninsure], cons acc
#     suest m1 m2, vce(cluster cityid) noomitted
#     test [m1_Prepaid = m2_Prepaid], cons
#     suest replay (no arguments) and suest . (technical note, p. 4)
#     predict sc*, scores (p. 3)
#     suest stored results e() (p. 16)
#   Example 2 — Testing proportionality on income.dta (pp. 11–13):
#     use "income.dta", clear
#     regress inc edu exp male
#     est store Inc
#     probit promo edu exp male, nolog
#     est store Promo
#     suest Inc Promo, vce(cluster famid)
#     testnl [Inc_mean]edu/[Promo_promo]edu = [Inc_mean]exp/[Promo_promo]exp = [Inc_mean]male/[Promo_promo]male
#     testnl ([Inc_mean]edu*[Promo_promo]exp = [Inc_mean]exp*[Promo_promo]edu) ([Inc_mean]edu*[Promo_promo]male = [Inc_mean]male*[Promo_promo]edu)
#   Example 3 — Stacked logit vs suest equivalence (pp. 14–15, synthetic dataset):
#     generate zero = 0
#     generate one = 1
#     generate two = 2
#     stack id y1 x1 zero one id y2 zero x2 two, into(id y z1 z2 model)
#     generate model2 = (model==2)
#     logit y model2 z1 z2, vce(cluster id)
#     test _b[z1] = _b[z2]
#     logit y1 x1, vce(robust)
#     logit y1 x1 / estimates store M1 / logit y2 x2 / estimates store M2 / suest M1 M2 / test [M1]x1=[M2]x2
#
# Not runnable verbatim (no dataset/output given in rsuest.txt):
#   - p. 4 syntax template: suest name1 [ name2 ... ] [ , vce(cluster clustvar) ]
#   - p. 11 clogit IIA fragment (dataset from [CM] cmclogit, no printed output)

# Helper: extract output lines starting at a command marker until the next marker.
section_res <- function(res, start_tag, end_tag = NULL) {
  start_idx <- grep(paste0("^", start_tag, "$"), res$lines)
  expect_true(length(start_idx) >= 1L, info = paste("Missing section marker:", start_tag))
  if (length(start_idx) == 0L) return(res)
  s <- start_idx[[1]] + 1L
  if (!is.null(end_tag)) {
    end_idx <- grep(paste0("^", end_tag, "$"), res$lines)
    end_idx <- end_idx[end_idx > s]
    e <- if (length(end_idx) >= 1L) end_idx[[1]] - 1L else length(res$lines)
  } else {
    e <- length(res$lines)
  }
  out <- res
  out$lines <- if (s <= e) res$lines[s:e] else character()
  out$output <- paste(out$lines, collapse = "\n")
  out
}

# Helper: slice lines inside an equation block header (e.g. "m1_Prepaid").
eq_res <- function(res, eq_name, next_eq = NULL) {
  start_idx <- grep(paste0("^\\s*", eq_name, "\\s*$"), res$lines)
  expect_true(length(start_idx) >= 1L, info = paste("Missing equation header:", eq_name, "\n", res$output))
  if (length(start_idx) == 0L) return(res)
  s <- start_idx[[1]] + 1L
  if (!is.null(next_eq)) {
    end_idx <- grep(paste0("^\\s*", next_eq, "\\s*$"), res$lines)
    end_idx <- end_idx[end_idx >= s]
    e <- if (length(end_idx) >= 1L) end_idx[[1]] - 1L else length(res$lines)
  } else {
    e <- length(res$lines)
  }
  out <- res
  out$lines <- if (s <= e) res$lines[s:e] else character()
  out$output <- paste(out$lines, collapse = "\n")
  out
}

test_that("suest: Example 1 — mlogit IIA, estimates, hausman, suest m1 m2 / m1 m3 / m* / cluster(cityid) on sysdsn4.dta (pp. 5–10)", {
  res <- run_manual_example(
    c(
      'use "sysdsn4.dta", clear',
      'display "===SEC_MLOGIT==="',
      "mlogit insure age male",
      "estimates title: All three insurance forms",
      "estimates store m1",
      'quietly mlogit insure age male if insure != "Uninsure":insure',
      'estimates title: insure != "Uninsure":insure',
      "estimates store m2",
      'quietly mlogit insure age male if insure != "Prepaid":insure',
      'estimates title: insure != "Prepaid":insure',
      "estimates store m3",
      'display "===SEC_ESTDIR==="',
      "estimates dir",
      'display "===SEC_ESTTAB==="',
      "estimates table m1 m2 m3, star stats(N ll) keep(Prepaid: Uninsure:)",
      'display "===SEC_H21==="',
      "hausman m2 m1, alleqs constant",
      'display "===SEC_H31==="',
      "hausman m3 m1, alleqs constant",
      'display "===SEC_S12==="',
      "suest m1 m2, noomitted",
      'display "S12_N=" e(N)',
      'display "S12_RANK=" e(rank)',
      'display "S12_CMD=" e(cmd)',
      'display "S12_NAMES=" e(names)',
      'display "S12_VCE=" e(vce)',
      'display "S12_VCETYPE=" e(vcetype)',
      'display "S12_PROPS=" e(properties)',
      'display "S12_EQ1=" e(eqnames1)',
      'display "S12_EQ2=" e(eqnames2)',
      'display "S12_B_C=" colsof(e(b))',
      'display "S12_V_R=" rowsof(e(V))',
      'display "S12_V_C=" colsof(e(V))',
      'display "S12_B_M1P_AGE=" _b[m1_Prepaid:age]',
      'display "S12_SE_M1P_AGE=" _se[m1_Prepaid:age]',
      'display "S12_B_M2P_MALE=" _b[m2_Prepaid:male]',
      'display "S12_SE_M2P_MALE=" _se[m2_Prepaid:male]',
      'display "===SEC_T12==="',
      "test [m1_Prepaid = m2_Prepaid], cons",
      'display "T12_CHI2=" r(chi2)',
      'display "T12_DF=" r(df)',
      'display "T12_P=" r(p)',
      'display "===SEC_S13==="',
      "suest m1 m3, noomitted",
      'display "===SEC_T13==="',
      "test [m1_Uninsure = m3_Uninsure], cons",
      'display "T13_CHI2=" r(chi2)',
      'display "T13_DF=" r(df)',
      'display "T13_P=" r(p)',
      'display "===SEC_SMSTAR==="',
      "suest m*, noomitted",
      'display "SM_NAMES=" e(names)',
      'display "===SEC_TMSTAR==="',
      "test [m1_Prepaid = m2_Prepaid] , cons notest",
      "test [m1_Uninsure = m3_Uninsure], cons acc",
      'display "TM_CHI2=" r(chi2)',
      'display "TM_DF=" r(df)',
      'display "TM_P=" r(p)',
      'display "===SEC_S12CL==="',
      "suest m1 m2, vce(cluster cityid) noomitted",
      'display "SCL_N=" e(N)',
      'display "SCL_NCLUST=" e(N_clust)',
      'display "SCL_CLUSTVAR=" e(clustvar)',
      'display "SCL_VCE=" e(vce)',
      'display "===SEC_T12CL==="',
      "test [m1_Prepaid = m2_Prepaid], cons",
      'display "TCL_CHI2=" r(chi2)',
      'display "TCL_DF=" r(df)',
      'display "TCL_P=" r(p)',
      'display "===SEC_END==="'
    ),
    data = c("sysdsn4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # --- mlogit insure age male (p. 5) ---
  s_ml <- section_res(res, "===SEC_MLOGIT===", "===SEC_ESTDIR===")
  expect_manual_output_match(s_ml, "Iteration\\s+0:\\s+Log likelihood\\s+=\\s+-555\\.85446")
  expect_manual_output_match(s_ml, "Iteration\\s+1:\\s+Log likelihood\\s+=\\s+-551\\.32973")
  expect_manual_output_match(s_ml, "Iteration\\s+2:\\s+Log likelihood\\s+=\\s+-551\\.32802")
  expect_manual_output_match(s_ml, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(s_ml, "LR\\s+chi2\\(4\\)\\s+=\\s+9\\.05")
  expect_manual_output_match(s_ml, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0598")
  expect_manual_output_match(s_ml, "Log\\s+likelihood\\s+=\\s+-551\\.32802")
  expect_manual_output_match(s_ml, "Pseudo\\s+R2\\s+=\\s+0\\.0081")
  expect_manual_output_match(s_ml, "Indemnity\\s+\\(base outcome\\)")
  ml_p <- eq_res(s_ml, "Prepaid", "Uninsure")
  expect_manual_row_approx(ml_p, "^\\s*age\\s+", c(-0.0100251, 0.0060181, -1.67, 0.096, -0.0218204, 0.0017702), tol = 1e-3, label = "mlogit Prepaid age")
  expect_manual_row_approx(ml_p, "^\\s*male\\s+", c(0.5095747, 0.1977893, 2.58, 0.010, 0.1219147, 0.8972346), tol = 1e-3, label = "mlogit Prepaid male")
  expect_manual_row_approx(ml_p, "^\\s*_cons\\s+", c(0.2633838, 0.2787575, 0.94, 0.345, -0.2829708, 0.8097383), tol = 1e-3, label = "mlogit Prepaid _cons")
  ml_u <- eq_res(s_ml, "Uninsure")
  expect_manual_row_approx(ml_u, "^\\s*age\\s+", c(-0.0051925, 0.0113821, -0.46, 0.648, -0.0275011, 0.0171161), tol = 1e-3, label = "mlogit Uninsure age")
  expect_manual_row_approx(ml_u, "^\\s*male\\s+", c(0.4748547, 0.3618462, 1.31, 0.189, -0.2343508, 1.18406), tol = 1e-3, label = "mlogit Uninsure male")
  expect_manual_row_approx(ml_u, "^\\s*_cons\\s+", c(-1.756843, 0.5309602, -3.31, 0.001, -2.797506, -0.7161803), tol = 1e-3, label = "mlogit Uninsure _cons")

  # --- estimates dir (p. 6) ---
  s_ed <- section_res(res, "===SEC_ESTDIR===", "===SEC_ESTTAB===")
  expect_manual_output_match(s_ed, "m1\\s+mlogit\\s+insure\\s+9\\s+All three insurance forms")
  expect_manual_output_match(s_ed, 'm2\\s+mlogit\\s+insure\\s+6\\s+insure != "Uninsure":insure')
  expect_manual_output_match(s_ed, 'm3\\s+mlogit\\s+insure\\s+6\\s+insure != "Prepaid":insure')

  # --- estimates table (p. 6) ---
  s_et <- section_res(res, "===SEC_ESTTAB===", "===SEC_H21===")
  et_p <- eq_res(s_et, "Prepaid", "Uninsure")
  expect_manual_row_approx(et_p, "^\\s*age\\s+", c(-0.01002511, -0.01015205), tol = 1e-6, label = "esttab Prepaid age")
  expect_manual_row_approx(et_p, "^\\s*male\\s+", c(0.50957468, 0.51440033), tol = 1e-6, label = "esttab Prepaid male")
  expect_manual_output_match(et_p, "male\\s+\\.50957468\\*\\*\\s+\\.51440033\\*\\*")
  expect_manual_row_approx(et_p, "^\\s*_cons\\s+", c(0.26338378, 0.26780432), tol = 1e-6, label = "esttab Prepaid _cons")
  et_u <- eq_res(s_et, "Uninsure", "Statistics")
  expect_manual_row_approx(et_u, "^\\s*age\\s+", c(-0.00519249, -0.00410547), tol = 1e-6, label = "esttab Uninsure age")
  expect_manual_row_approx(et_u, "^\\s*male\\s+", c(0.47485472, 0.45910738), tol = 1e-6, label = "esttab Uninsure male")
  expect_manual_output_match(et_u, "_cons\\s+-1\\.7568431\\*\\*\\*\\s+-1\\.8017743\\*\\*\\*")
  expect_manual_output_match(s_et, "N\\s+615\\s+570\\s+338")
  expect_manual_output_match(s_et, "ll\\s+-551\\.32802\\s+-390\\.48643\\s+-131\\.76807")

  # --- hausman m2 m1, alleqs constant (p. 6) ---
  s_h21 <- section_res(res, "===SEC_H21===", "===SEC_H31===")
  expect_manual_row_approx(s_h21, "^\\s*age\\s+", c(-0.0101521, -0.0100251, -0.0001269), tol = 5e-5, label = "h21 age")
  expect_manual_row_approx(s_h21, "^\\s*male\\s+", c(0.5144003, 0.5095747, 0.0048256, 0.0123338), tol = 5e-5, label = "h21 male")
  expect_manual_row_approx(s_h21, "^\\s*_cons\\s+", c(0.2678043, 0.2633838, 0.0044205), tol = 5e-5, label = "h21 _cons")
  expect_manual_output_match(s_h21, "=\\s*0\\.08")
  expect_manual_output_match(s_h21, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.9944")
  expect_manual_output_match(s_h21, "V_b-V_B is not positive definite")

  # --- hausman m3 m1, alleqs constant (p. 7) ---
  s_h31 <- section_res(res, "===SEC_H31===", "===SEC_S12===")
  expect_manual_row_approx(s_h31, "^\\s*age\\s+", c(-0.0041055, -0.0051925, 0.001087, 0.0021355), tol = 5e-5, label = "h31 age")
  expect_manual_row_approx(s_h31, "^\\s*male\\s+", c(0.4591074, 0.4748547, -0.0157473), tol = 5e-5, label = "h31 male")
  expect_manual_row_approx(s_h31, "^\\s*_cons\\s+", c(-1.801774, -1.756843, -0.0449311, 0.1333421), tol = 5e-4, label = "h31 _cons")
  expect_manual_output_match(s_h31, "=\\s*-0\\.18")
  expect_manual_output_match(s_h31, "Warning:\\s+chi2\\s+<\\s+0")

  # --- suest m1 m2, noomitted (p. 7) ---
  s_s12 <- section_res(res, "===SEC_S12===", "===SEC_T12===")
  expect_manual_output_match(s_s12, "Simultaneous\\s+results\\s+for\\s+m1,\\s+m2\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(s_s12, "Robust")
  expect_manual_output_match(s_s12, "m1_Indemnity")
  expect_manual_output_match(s_s12, "m2_Indemnity")
  s12_m1p <- eq_res(s_s12, "m1_Prepaid", "m1_Uninsure")
  expect_manual_row_approx(s12_m1p, "^\\s*age\\s+", c(-0.0100251, 0.0059403, -1.69, 0.091, -0.0216679, 0.0016176), tol = 1e-3, label = "s12 m1_Prepaid age")
  expect_manual_row_approx(s12_m1p, "^\\s*male\\s+", c(0.5095747, 0.1988159, 2.56, 0.010, 0.1199027, 0.8992467), tol = 1e-3, label = "s12 m1_Prepaid male")
  expect_manual_row_approx(s12_m1p, "^\\s*_cons\\s+", c(0.2633838, 0.277307, 0.95, 0.342, -0.280128, 0.8068956), tol = 1e-3, label = "s12 m1_Prepaid _cons")
  s12_m1u <- eq_res(s_s12, "m1_Uninsure", "m2_Indemnity")
  expect_manual_row_approx(s12_m1u, "^\\s*age\\s+", c(-0.0051925, 0.0109005, -0.48, 0.634, -0.0265571, 0.0161721), tol = 1e-3, label = "s12 m1_Uninsure age")
  expect_manual_row_approx(s12_m1u, "^\\s*male\\s+", c(0.4748547, 0.3677326, 1.29, 0.197, -0.2458879, 1.195597), tol = 1e-3, label = "s12 m1_Uninsure male")
  expect_manual_row_approx(s12_m1u, "^\\s*_cons\\s+", c(-1.756843, 0.4971383, -3.53, 0.000, -2.731216, -0.78247), tol = 1e-3, label = "s12 m1_Uninsure _cons")
  s12_m2p <- eq_res(s_s12, "m2_Prepaid")
  expect_manual_row_approx(s12_m2p, "^\\s*age\\s+", c(-0.0101521, 0.0058988, -1.72, 0.085, -0.0217135, 0.0014094), tol = 1e-3, label = "s12 m2_Prepaid age")
  expect_manual_row_approx(s12_m2p, "^\\s*male\\s+", c(0.5144003, 0.1996133, 2.58, 0.010, 0.1231654, 0.9056352), tol = 1e-3, label = "s12 m2_Prepaid male")
  expect_manual_row_approx(s12_m2p, "^\\s*_cons\\s+", c(0.2678043, 0.2744019, 0.98, 0.329, -0.2700134, 0.8056221), tol = 1e-3, label = "s12 m2_Prepaid _cons")

  # Stored e() results (p. 16)
  expect_equal(manual_num(res, "S12_N"), 615)
  expect_equal(manual_num(res, "S12_RANK"), 9)
  expect_identical(manual_tag(res, "S12_CMD"), "suest")
  expect_identical(manual_tag(res, "S12_NAMES"), "m1 m2")
  expect_identical(manual_tag(res, "S12_VCE"), "robust")
  expect_identical(manual_tag(res, "S12_VCETYPE"), "Robust")
  expect_identical(manual_tag(res, "S12_PROPS"), "b V")
  expect_identical(manual_tag(res, "S12_EQ1"), "Indemnity Prepaid Uninsure")
  expect_identical(manual_tag(res, "S12_EQ2"), "Indemnity Prepaid")
  expect_equal(manual_num(res, "S12_B_M1P_AGE"), -0.0100251, tolerance = 1e-6)
  expect_equal(manual_num(res, "S12_SE_M1P_AGE"), 0.0059403, tolerance = 1e-6)
  expect_equal(manual_num(res, "S12_B_M2P_MALE"), 0.5144003, tolerance = 1e-6)
  expect_equal(manual_num(res, "S12_SE_M2P_MALE"), 0.1996133, tolerance = 1e-6)

  # --- test [m1_Prepaid = m2_Prepaid], cons (p. 8) ---
  s_t12 <- section_res(res, "===SEC_T12===", "===SEC_S13===")
  expect_manual_output_match(s_t12, "\\(\\s*1\\)\\s+\\[m1_Prepaid\\]age\\s+-\\s+\\[m2_Prepaid\\]age\\s+=\\s+0")
  expect_manual_output_match(s_t12, "\\(\\s*2\\)\\s+\\[m1_Prepaid\\]male\\s+-\\s+\\[m2_Prepaid\\]male\\s+=\\s+0")
  expect_manual_output_match(s_t12, "\\(\\s*3\\)\\s+\\[m1_Prepaid\\]_cons\\s+-\\s+\\[m2_Prepaid\\]_cons\\s+=\\s+0")
  expect_manual_output_match(s_t12, "chi2\\(\\s*3\\)\\s*=\\s*0\\.89")
  expect_manual_output_match(s_t12, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.8266")
  expect_equal(manual_num(res, "T12_CHI2"), 0.89, tolerance = 5e-3)
  expect_equal(manual_num(res, "T12_DF"), 3)
  expect_equal(manual_num(res, "T12_P"), 0.8266, tolerance = 5e-4)

  # --- suest m1 m3, noomitted (p. 8) ---
  s_s13 <- section_res(res, "===SEC_S13===", "===SEC_T13===")
  expect_manual_output_match(s_s13, "Simultaneous\\s+results\\s+for\\s+m1,\\s+m3\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  s13_m1p <- eq_res(s_s13, "m1_Prepaid", "m1_Uninsure")
  expect_manual_row_approx(s13_m1p, "^\\s*age\\s+", c(-0.0100251, 0.0059403, -1.69, 0.091, -0.0216679, 0.0016176), tol = 1e-3, label = "s13 m1_Prepaid age")
  s13_m1u <- eq_res(s_s13, "m1_Uninsure", "m3_Indemnity")
  expect_manual_row_approx(s13_m1u, "^\\s*_cons\\s+", c(-1.756843, 0.4971383, -3.53, 0.000, -2.731216, -0.78247), tol = 1e-3, label = "s13 m1_Uninsure _cons")
  s13_m3u <- eq_res(s_s13, "m3_Uninsure")
  expect_manual_row_approx(s13_m3u, "^\\s*age\\s+", c(-0.0041055, 0.0111185, -0.37, 0.712, -0.0258974, 0.0176865), tol = 1e-3, label = "s13 m3_Uninsure age")
  expect_manual_row_approx(s13_m3u, "^\\s*male\\s+", c(0.4591074, 0.3601307, 1.27, 0.202, -0.2467357, 1.164951), tol = 1e-3, label = "s13 m3_Uninsure male")
  expect_manual_row_approx(s13_m3u, "^\\s*_cons\\s+", c(-1.801774, 0.5226351, -3.45, 0.001, -2.82612, -0.7774283), tol = 1e-3, label = "s13 m3_Uninsure _cons")

  # --- test [m1_Uninsure = m3_Uninsure], cons (p. 8) ---
  s_t13 <- section_res(res, "===SEC_T13===", "===SEC_SMSTAR===")
  expect_manual_output_match(s_t13, "chi2\\(\\s*3\\)\\s*=\\s*1\\.49")
  expect_manual_output_match(s_t13, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.6845")
  expect_equal(manual_num(res, "T13_CHI2"), 1.49, tolerance = 5e-3)
  expect_equal(manual_num(res, "T13_DF"), 3)
  expect_equal(manual_num(res, "T13_P"), 0.6845, tolerance = 5e-4)

  # --- suest m*, noomitted (p. 9) ---
  s_sm <- section_res(res, "===SEC_SMSTAR===", "===SEC_TMSTAR===")
  expect_manual_output_match(s_sm, "Simultaneous\\s+results\\s+for\\s+m1,\\s+m2,\\s+m3\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_identical(manual_tag(res, "SM_NAMES"), "m1 m2 m3")
  sm_m2p <- eq_res(s_sm, "m2_Prepaid", "m3_Indemnity")
  expect_manual_row_approx(sm_m2p, "^\\s*age\\s+", c(-0.0101521, 0.0058988, -1.72, 0.085, -0.0217135, 0.0014094), tol = 1e-3, label = "sm m2_Prepaid age")
  sm_m3u <- eq_res(s_sm, "m3_Uninsure")
  expect_manual_row_approx(sm_m3u, "^\\s*_cons\\s+", c(-1.801774, 0.5226351, -3.45, 0.001, -2.82612, -0.7774283), tol = 1e-3, label = "sm m3_Uninsure _cons")

  # --- accumulated test across all 3 models (p. 9) ---
  s_tm <- section_res(res, "===SEC_TMSTAR===", "===SEC_S12CL===")
  expect_manual_output_match(s_tm, "\\(\\s*6\\)\\s+\\[m1_Uninsure\\]_cons\\s+-\\s+\\[m3_Uninsure\\]_cons\\s+=\\s+0")
  expect_manual_output_match(s_tm, "chi2\\(\\s*6\\)\\s*=\\s*1\\.95")
  expect_manual_output_match(s_tm, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.9240")
  expect_equal(manual_num(res, "TM_CHI2"), 1.95, tolerance = 5e-3)
  expect_equal(manual_num(res, "TM_DF"), 6)
  expect_equal(manual_num(res, "TM_P"), 0.9240, tolerance = 5e-4)

  # --- suest m1 m2, vce(cluster cityid) noomitted (p. 10) ---
  s_cl <- section_res(res, "===SEC_S12CL===", "===SEC_T12CL===")
  expect_manual_output_match(s_cl, "Simultaneous\\s+results\\s+for\\s+m1,\\s+m2\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(s_cl, "\\(Std\\. err\\. adjusted for 260 clusters in cityid\\)")
  scl_m1p <- eq_res(s_cl, "m1_Prepaid", "m1_Uninsure")
  expect_manual_row_approx(scl_m1p, "^\\s*age\\s+", c(-0.0100251, 0.005729, -1.75, 0.080, -0.0212538, 0.0012035), tol = 1e-3, label = "scl m1_Prepaid age")
  expect_manual_row_approx(scl_m1p, "^\\s*male\\s+", c(0.5095747, 0.1910496, 2.67, 0.008, 0.1351244, 0.884025), tol = 1e-3, label = "scl m1_Prepaid male")
  expect_manual_row_approx(scl_m1p, "^\\s*_cons\\s+", c(0.2633838, 0.2698797, 0.98, 0.329, -0.2655708, 0.7923384), tol = 1e-3, label = "scl m1_Prepaid _cons")
  scl_m1u <- eq_res(s_cl, "m1_Uninsure", "m2_Indemnity")
  expect_manual_row_approx(scl_m1u, "^\\s*age\\s+", c(-0.0051925, 0.0104374, -0.50, 0.619, -0.0256495, 0.0152645), tol = 1e-3, label = "scl m1_Uninsure age")
  expect_manual_row_approx(scl_m1u, "^\\s*male\\s+", c(0.4748547, 0.3774021, 1.26, 0.208, -0.2648399, 1.214549), tol = 1e-3, label = "scl m1_Uninsure male")
  expect_manual_row_approx(scl_m1u, "^\\s*_cons\\s+", c(-1.756843, 0.4916613, -3.57, 0.000, -2.720481, -0.7932048), tol = 1e-3, label = "scl m1_Uninsure _cons")
  scl_m2p <- eq_res(s_cl, "m2_Prepaid")
  expect_manual_row_approx(scl_m2p, "^\\s*age\\s+", c(-0.0101521, 0.0057164, -1.78, 0.076, -0.0213559, 0.0010518), tol = 1e-3, label = "scl m2_Prepaid age")
  expect_manual_row_approx(scl_m2p, "^\\s*male\\s+", c(0.5144003, 0.1921385, 2.68, 0.007, 0.1378158, 0.8909848), tol = 1e-3, label = "scl m2_Prepaid male")
  expect_manual_row_approx(scl_m2p, "^\\s*_cons\\s+", c(0.2678043, 0.2682193, 1.00, 0.318, -0.2578959, 0.7935045), tol = 1e-3, label = "scl m2_Prepaid _cons")
  expect_equal(manual_num(res, "SCL_N"), 615)
  expect_equal(manual_num(res, "SCL_NCLUST"), 260)
  expect_identical(manual_tag(res, "SCL_CLUSTVAR"), "cityid")
  expect_identical(manual_tag(res, "SCL_VCE"), "cluster")

  # --- clustered test (p. 10) ---
  s_tcl <- section_res(res, "===SEC_T12CL===", "===SEC_END===")
  expect_manual_output_match(s_tcl, "chi2\\(\\s*3\\)\\s*=\\s*0\\.79")
  expect_manual_output_match(s_tcl, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.8529")
  expect_equal(manual_num(res, "TCL_CHI2"), 0.79, tolerance = 5e-3)
  expect_equal(manual_num(res, "TCL_DF"), 3)
  expect_equal(manual_num(res, "TCL_P"), 0.8529, tolerance = 5e-4)
})

test_that("suest: Example 2 — regress + probit proportionality with vce(cluster famid) and testnl on income.dta (pp. 11–13)", {
  res <- run_manual_example(
    c(
      'use "income.dta", clear',
      'display "===SEC_REG==="',
      "regress inc edu exp male",
      "est store Inc",
      'display "===SEC_PROBIT==="',
      "probit promo edu exp male, nolog",
      "est store Promo",
      'display "===SEC_SUEST==="',
      "suest Inc Promo, vce(cluster famid)",
      'display "E_N=" e(N)',
      'display "E_NCLUST=" e(N_clust)',
      'display "E_CLUSTVAR=" e(clustvar)',
      'display "E_NAMES=" e(names)',
      'display "E_LNVAR_B=" _b[Inc_lnvar:_cons]',
      'display "E_LNVAR_SE=" _se[Inc_lnvar:_cons]',
      'display "===SEC_TNL1==="',
      "testnl [Inc_mean]edu/[Promo_promo]edu = [Inc_mean]exp/[Promo_promo]exp = [Inc_mean]male/[Promo_promo]male",
      'display "TNL1_CHI2=" r(chi2)',
      'display "TNL1_DF=" r(df)',
      'display "TNL1_P=" r(p)',
      'display "===SEC_TNL2==="',
      "testnl ([Inc_mean]edu*[Promo_promo]exp = [Inc_mean]exp*[Promo_promo]edu) ([Inc_mean]edu*[Promo_promo]male = [Inc_mean]male*[Promo_promo]edu)",
      'display "TNL2_CHI2=" r(chi2)',
      'display "TNL2_DF=" r(df)',
      'display "TNL2_P=" r(p)',
      'display "===SEC_END==="'
    ),
    data = c("income")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # --- regress inc edu exp male (p. 11) ---
  s_reg <- section_res(res, "===SEC_REG===", "===SEC_PROBIT===")
  expect_manual_row_approx(s_reg, "^\\s*Model\\s+", c(2058.44672, 3, 686.148908), tol = 1e-4, label = "reg Model SS")
  expect_manual_row_approx(s_reg, "^\\s*Residual\\s+", c(4424.05183, 273, 16.2053181), tol = 1e-4, label = "reg Resid SS")
  expect_manual_row_approx(s_reg, "^\\s*Total\\s+", c(6482.49855, 276, 23.4873136), tol = 1e-4, label = "reg Total SS")
  expect_manual_output_match(s_reg, "Number\\s+of\\s+obs\\s+=\\s+277")
  expect_manual_output_match(s_reg, "F\\(3,\\s*273\\)\\s+=\\s+42\\.34")
  expect_manual_output_match(s_reg, "Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(s_reg, "R-squared\\s+=\\s+0\\.3175")
  expect_manual_output_match(s_reg, "Adj R-squared\\s+=\\s+0\\.3100")
  expect_manual_output_match(s_reg, "Root MSE\\s+=\\s+4\\.0256")
  expect_manual_row_approx(s_reg, "^\\s*edu\\s+", c(2.213707, 0.243247, 9.10, 0.000, 1.734828, 2.692585), tol = 1e-3, label = "reg edu")
  expect_manual_row_approx(s_reg, "^\\s*exp\\s+", c(1.47293, 0.231044, 6.38, 0.000, 1.018076, 1.927785), tol = 1e-3, label = "reg exp")
  expect_manual_row_approx(s_reg, "^\\s*male\\s+", c(0.5381153, 0.4949466, 1.09, 0.278, -0.436282, 1.512513), tol = 1e-3, label = "reg male")
  expect_manual_row_approx(s_reg, "^\\s*_cons\\s+", c(1.255497, 0.3115808, 4.03, 0.000, 0.642091, 1.868904), tol = 1e-3, label = "reg _cons")

  # --- probit promo edu exp male, nolog (p. 12) ---
  s_pr <- section_res(res, "===SEC_PROBIT===", "===SEC_SUEST===")
  expect_manual_output_match(s_pr, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+277")
  expect_manual_output_match(s_pr, "LR\\s+chi2\\(3\\)\\s+=\\s+49\\.76")
  expect_manual_output_match(s_pr, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(s_pr, "Log\\s+likelihood\\s+=\\s+-158\\.43888")
  expect_manual_output_match(s_pr, "Pseudo\\s+R2\\s+=\\s+0\\.1357")
  expect_manual_row_approx(s_pr, "^\\s*edu\\s+", c(0.4593002, 0.0898537, 5.11, 0.000, 0.2831901, 0.6354102), tol = 1e-3, label = "probit edu")
  expect_manual_row_approx(s_pr, "^\\s*exp\\s+", c(0.3593023, 0.0805774, 4.46, 0.000, 0.2013735, 0.5172312), tol = 1e-3, label = "probit exp")
  expect_manual_row_approx(s_pr, "^\\s*male\\s+", c(0.2079983, 0.1656413, 1.26, 0.209, -0.1166527, 0.5326494), tol = 1e-3, label = "probit male")
  expect_manual_row_approx(s_pr, "^\\s*_cons\\s+", c(-0.464622, 0.1088166, -4.27, 0.000, -0.6778985, -0.2513454), tol = 1e-3, label = "probit _cons")

  # --- suest Inc Promo, vce(cluster famid) (p. 12) ---
  s_su <- section_res(res, "===SEC_SUEST===", "===SEC_TNL1===")
  expect_manual_output_match(s_su, "Simultaneous\\s+results\\s+for\\s+Inc,\\s+Promo\\s+Number\\s+of\\s+obs\\s+=\\s+277")
  expect_manual_output_match(s_su, "\\(Std\\. err\\. adjusted for 135 clusters in famid\\)")
  su_mean <- eq_res(s_su, "Inc_mean", "Inc_lnvar")
  expect_manual_row_approx(su_mean, "^\\s*edu\\s+", c(2.213707, 0.2483907, 8.91, 0.000, 1.72687, 2.700543), tol = 1e-3, label = "Inc_mean edu")
  expect_manual_row_approx(su_mean, "^\\s*exp\\s+", c(1.47293, 0.1890583, 7.79, 0.000, 1.102383, 1.843478), tol = 1e-3, label = "Inc_mean exp")
  expect_manual_row_approx(su_mean, "^\\s*male\\s+", c(0.5381153, 0.4979227, 1.08, 0.280, -0.4377952, 1.514026), tol = 1e-3, label = "Inc_mean male")
  expect_manual_row_approx(su_mean, "^\\s*_cons\\s+", c(1.255497, 0.3374977, 3.72, 0.000, 0.594014, 1.916981), tol = 1e-3, label = "Inc_mean _cons")
  su_lv <- eq_res(s_su, "Inc_lnvar", "Promo_promo")
  expect_manual_row_approx(su_lv, "^\\s*_cons\\s+", c(2.785339, 0.079597, 34.99, 0.000, 2.629332, 2.941347), tol = 1e-3, label = "Inc_lnvar _cons")
  su_pm <- eq_res(s_su, "Promo_promo")
  expect_manual_row_approx(su_pm, "^\\s*edu\\s+", c(0.4593002, 0.0886982, 5.18, 0.000, 0.2854549, 0.6331454), tol = 1e-3, label = "Promo_promo edu")
  expect_manual_row_approx(su_pm, "^\\s*exp\\s+", c(0.3593023, 0.079772, 4.50, 0.000, 0.2029522, 0.5156525), tol = 1e-3, label = "Promo_promo exp")
  expect_manual_row_approx(su_pm, "^\\s*male\\s+", c(0.2079983, 0.1691053, 1.23, 0.219, -0.1234419, 0.5394386), tol = 1e-3, label = "Promo_promo male")
  expect_manual_row_approx(su_pm, "^\\s*_cons\\s+", c(-0.464622, 0.1042169, -4.46, 0.000, -0.6688833, -0.2603607), tol = 1e-3, label = "Promo_promo _cons")
  expect_equal(manual_num(res, "E_N"), 277)
  expect_equal(manual_num(res, "E_NCLUST"), 135)
  expect_identical(manual_tag(res, "E_CLUSTVAR"), "famid")
  expect_identical(manual_tag(res, "E_NAMES"), "Inc Promo")
  expect_equal(manual_num(res, "E_LNVAR_B"), 2.785339, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_LNVAR_SE"), 0.079597, tolerance = 1e-5)

  # --- testnl ratios (p. 13) ---
  s_tnl1 <- section_res(res, "===SEC_TNL1===", "===SEC_TNL2===")
  expect_manual_output_match(s_tnl1, "chi2\\(2\\)\\s*=\\s*0\\.61")
  expect_manual_output_match(s_tnl1, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.7385")
  expect_equal(manual_num(res, "TNL1_CHI2"), 0.61, tolerance = 5e-3)
  expect_equal(manual_num(res, "TNL1_DF"), 2)
  expect_equal(manual_num(res, "TNL1_P"), 0.7385, tolerance = 5e-4)

  # --- testnl cross-products (p. 13) ---
  s_tnl2 <- section_res(res, "===SEC_TNL2===", "===SEC_END===")
  expect_manual_output_match(s_tnl2, "chi2\\(2\\)\\s*=\\s*0\\.46")
  expect_manual_output_match(s_tnl2, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.7936")
  expect_equal(manual_num(res, "TNL2_CHI2"), 0.46, tolerance = 5e-3)
  expect_equal(manual_num(res, "TNL2_DF"), 2)
  expect_equal(manual_num(res, "TNL2_P"), 0.7936, tolerance = 5e-4)
})

test_that("suest: replay (no args) and suest . match vce(robust) (pp. 1, 4)", {
  res <- run_manual_example(
    c(
      'use "income.dta", clear',
      "probit promo edu exp male, vce(robust) nolog",
      'display "R_SE_EDU=" _se[edu]',
      'display "R_SE_EXP=" _se[exp]',
      "probit promo edu exp male, nolog",
      'display "===SEC_DOT==="',
      "suest .",
      'display "D_SE_EDU=" _se[promo:edu]',
      'display "D_SE_EXP=" _se[promo:exp]',
      'display "===SEC_REPLAY==="',
      "suest",
      'display "===SEC_END==="'
    ),
    data = c("income")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "D_SE_EDU"), manual_num(res, "R_SE_EDU"), tolerance = 1e-6)
  expect_equal(manual_num(res, "D_SE_EXP"), manual_num(res, "R_SE_EXP"), tolerance = 1e-6)
  s_rep <- section_res(res, "===SEC_REPLAY===", "===SEC_END===")
  expect_manual_output_match(s_rep, "Simultaneous\\s+results")
  expect_manual_row_approx(s_rep, "^\\s*edu\\s+", c(0.4593002), tol = 1e-4, label = "replay edu")
})

test_that("suest: predict sc*, scores after mlogit creates zero-sum equation-level scores (p. 3)", {
  res <- run_manual_example(
    c(
      'use "sysdsn4.dta", clear',
      "mlogit insure age male",
      "predict sc*, scores",
      "summarize sc*"
    ),
    data = c("sysdsn4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # mlogit with 3 outcomes (1 base) produces score variables; at the MLE, mean(score) = 0
  expect_manual_output_match(res, "sc1")
  expect_manual_row_approx(res, "^\\s*sc1\\s+", c(615, 0), tol = 1e-4, label = "sc1 obs and zero mean")
})

test_that("suest: Example 3 — stacked logit with vce(cluster id) matches suest M1 M2 (pp. 14–15)", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 120",
      "set seed 20250101",
      "generate id = _n",
      "generate x1 = rnormal()",
      "generate x2 = rnormal()",
      "generate u = rnormal()",
      "generate y1 = (0.4 + 0.8*x1 + 0.5*u + rnormal() > 0)",
      "generate y2 = (-0.2 + 0.3*x2 + 0.5*u + rnormal() > 0)",
      "preserve",
      "generate zero = 0                  // a variable that is always 0",
      "generate one     = 1               // a variable that is always 1",
      "generate two     = 2               // a variable that is always 2",
      "stack    id y1 x1 zero one         id y2 zero x2 two, into(id y z1 z2 model) clear",
      "generate model2 = (model==2)",
      "logit y model2 z1 z2, vce(cluster id)",
      'display "STK_B1=" _b[z1]',
      'display "STK_SE1=" _se[z1]',
      'display "STK_B2=" _b[z2]',
      'display "STK_SE2=" _se[z2]',
      "test _b[z1] = _b[z2]",
      'display "STK_CHI2=" r(chi2)',
      'display "STK_DF=" r(df)',
      'display "STK_P=" r(p)',
      "restore",
      "logit y1 x1, vce(robust)",
      'display "ROB_B1=" _b[x1]',
      'display "ROB_SE1=" _se[x1]',
      "logit y1 x1",
      "estimates store M1",
      "logit y2 x2",
      "estimates store M2",
      "suest M1 M2",
      'display "SU_B1=" _b[M1_y1:x1]',
      'display "SU_SE1=" _se[M1_y1:x1]',
      'display "SU_B2=" _b[M2_y2:x2]',
      'display "SU_SE2=" _se[M2_y2:x2]',
      "test [M1]x1=[M2]x2",
      'display "SU_CHI2=" r(chi2)',
      'display "SU_DF=" r(df)',
      'display "SU_P=" r(p)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Coefficients and SEs must match between stacked logit, standalone robust logit, and suest
  expect_equal(manual_num(res, "STK_B1"), manual_num(res, "ROB_B1"), tolerance = 1e-6)
  expect_equal(manual_num(res, "STK_SE1"), manual_num(res, "ROB_SE1"), tolerance = 1e-5)
  expect_equal(manual_num(res, "STK_B1"), manual_num(res, "SU_B1"), tolerance = 1e-6)
  expect_equal(manual_num(res, "STK_SE1"), manual_num(res, "SU_SE1"), tolerance = 1e-5)
  expect_equal(manual_num(res, "STK_B2"), manual_num(res, "SU_B2"), tolerance = 1e-6)
  expect_equal(manual_num(res, "STK_SE2"), manual_num(res, "SU_SE2"), tolerance = 1e-5)

  # Wald test statistics must match between stacked logit and suest
  expect_equal(manual_num(res, "STK_DF"), 1)
  expect_equal(manual_num(res, "SU_DF"), 1)
  expect_equal(manual_num(res, "STK_CHI2"), manual_num(res, "SU_CHI2"), tolerance = 1e-4)
  expect_equal(manual_num(res, "STK_P"), manual_num(res, "SU_P"), tolerance = 1e-4)
})
