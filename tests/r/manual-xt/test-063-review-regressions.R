# Regression tests for PR review findings (P0, P1, P2) across [XT].

test_that("review P0: XT state snapshot/restore/clear across estimates and quadchk", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "quietly xtlogit union age grade not_smsa, re",
      "estimates store m_logit",
      "predict p_logit_orig, pr",
      "quietly summarize p_logit_orig",
      'display "PL_ORIG=" r(mean)',
      "quietly xtprobit union age grade not_smsa, re",
      "predict p_probit, pr",
      "quietly summarize p_probit",
      'display "PP_ORIG=" r(mean)',
      "estimates restore m_logit",
      "predict p_logit_rest, pr",
      "gen double d_rest = abs(p_logit_rest - p_logit_orig)",
      "quietly summarize d_rest",
      'display "MAX_D_REST=" r(max)',
      # Unrelated non-quadrature command must clear last_quadchk
      "quietly regress union age grade",
      "capture noisily quadchk",
      'display "QCHK_AFTER_REG_RC=" _rc',
      # Gamma xtpoisson, re must also clear last_quadchk from a prior normal fit
      'use "airacc.dta", clear',
      "quietly xtpoisson i_cnt inprog, exposure(pmiles) normal",
      "quietly xtpoisson i_cnt inprog, exposure(pmiles) re",
      "capture noisily quadchk",
      'display "QCHK_AFTER_GAMMA_RC=" _rc'
    ),
    data = c("union", "airacc")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "MAX_D_REST", 0, tol = 1e-10)
  expect_true(manual_num(res, "QCHK_AFTER_REG_RC") != 0)
  expect_true(manual_num(res, "QCHK_AFTER_GAMMA_RC") != 0)
})

test_that("review P0: quadchk preserves censoring limits, if mask, and count_cens state", {
  res <- run_manual_example(
    c(
      'use "nlswork3.dta", clear',
      "quietly xttobit ln_wage i.union age grade if age <= 32, ul(1.9)",
      'display "N_ORIG=" e(N)',
      'display "N_RC_ORIG=" e(N_rc)',
      "predict e_before, e(.,1.9)",
      "quadchk, nooutput",
      'display "N_AFTER=" e(N)',
      'display "N_RC_AFTER=" e(N_rc)',
      "predict e_after, e(.,1.9)",
      "gen double d_e = abs(e_after - e_before)",
      "quietly summarize d_e",
      'display "MAX_D_E=" r(max)'
    ),
    data = "nlswork3"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "N_AFTER", manual_num(res, "N_ORIG"), tol = 1e-9)
  expect_manual_num_approx(res, "N_RC_AFTER", manual_num(res, "N_RC_ORIG"), tol = 1e-9)
  expect_true(manual_num(res, "N_RC_ORIG") > 0)
  expect_manual_num_approx(res, "MAX_D_E", 0, tol = 1e-10)
})

test_that("review P0: xtreg, cre predict xb/stdp and margins include xt_means and _cons", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "keep if inrange(idcode, 1, 200)",
      "quietly xtreg ln_wage grade age ttl_exp, cre",
      "predict xb_hat, xb",
      "predict stdp_hat, stdp",
      "bysort idcode: egen double m_grade = mean(grade) if e(sample)",
      "bysort idcode: egen double m_age = mean(age) if e(sample)",
      "bysort idcode: egen double m_ttl = mean(ttl_exp) if e(sample)",
      "matrix B = e(b)",
      "gen double xb_man = B[1,1]*grade + B[1,2]*age + B[1,3]*ttl_exp + B[1,4]*m_grade + B[1,5]*m_age + B[1,6]*m_ttl + B[1,7]",
      "gen double d_xb = abs(xb_hat - xb_man) if e(sample)",
      "quietly summarize d_xb",
      'display "MAX_D_XB=" r(max)',
      "quietly summarize stdp_hat if e(sample)",
      'display "STDP_MIN=" r(min)',
      'display "STDP_MAX=" r(max)',
      "quietly summarize xb_hat if e(sample)",
      'display "XB_MEAN=" r(mean)',
      "margins",
      "matrix MB = r(b)",
      'display "MARG_B=" MB[1,1]'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "MAX_D_XB", 0, tol = 1e-8)
  expect_true(manual_num(res, "STDP_MIN") > 0)
  expect_manual_num_approx(res, "MARG_B", manual_num(res, "XB_MEAN"), tol = 1e-6)
})

test_that("review P0: xtregar, fe e(V) is symmetric positive-definite", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "quietly xtregar invest mvalue kstock, fe rhotype(dw)",
      "matrix V = e(V)",
      'display "V11=" V[1,1]',
      'display "V12=" V[1,2]',
      'display "V13=" V[1,3]',
      'display "V21=" V[2,1]',
      'display "V22=" V[2,2]',
      'display "V23=" V[2,3]',
      'display "V31=" V[3,1]',
      'display "V32=" V[3,2]',
      'display "V33=" V[3,3]'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)
  v <- matrix(
    c(
      manual_num(res, "V11"), manual_num(res, "V12"), manual_num(res, "V13"),
      manual_num(res, "V21"), manual_num(res, "V22"), manual_num(res, "V23"),
      manual_num(res, "V31"), manual_num(res, "V32"), manual_num(res, "V33")
    ),
    nrow = 3, byrow = TRUE
  )
  expect_equal(v, t(v), tolerance = 1e-12)
  eigs <- eigen(v, symmetric = TRUE)$values
  expect_true(all(eigs > 0), info = paste("eigenvalues:", paste(eigs, collapse = ", ")))
})

test_that("review P0: nonlinear margins (xtheckman, xttobit, xtnbreg, xtmlogit) and 4-cat estat sd", {
  res_hk <- run_manual_example(
    c(
      'use "wagework.dta", clear',
      "xtset personid year",
      "quietly xtheckman wage age tenure, select(working = age market)",
      "margins, predict(psel) dydx(market)",
      "matrix BV = r(b)",
      "matrix VV = r(V)",
      'display "HK_DYDX_MKT=" BV[1,1]',
      'display "HK_VAR_MKT=" VV[1,1]',
      "margins, predict(ycond) dydx(market)",
      "matrix BV2 = r(b)",
      "matrix VV2 = r(V)",
      'display "HK_YC_MKT=" BV2[1,1]',
      'display "HK_YC_VAR=" VV2[1,1]'
    ),
    data = "wagework"
  )
  expect_identical(res_hk$status, 0L, info = res_hk$output)
  expect_true(abs(manual_num(res_hk, "HK_DYDX_MKT")) > 1e-5)
  expect_true(manual_num(res_hk, "HK_VAR_MKT") > 0)
  expect_true(manual_num(res_hk, "HK_YC_VAR") > 0)

  res_nb <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "quietly xtnbreg i_cnt inprog, exposure(pmiles)",
      "margins, predict(pr0(0,0))",
      "matrix B0 = r(b)",
      "margins, predict(pr0(1,1))",
      "matrix B1 = r(b)",
      "margins, predict(pr0(0,1))",
      "matrix B01 = r(b)",
      "margins, predict(pr0(2,.))",
      "matrix B2P = r(b)",
      'display "P0=" B0[1,1]',
      'display "P1=" B1[1,1]',
      'display "P01=" B01[1,1]',
      'display "P2P=" B2P[1,1]'
    ),
    data = "airacc"
  )
  expect_identical(res_nb$status, 0L, info = res_nb$output)
  p0 <- manual_num(res_nb, "P0")
  p1 <- manual_num(res_nb, "P1")
  p01 <- manual_num(res_nb, "P01")
  p2p <- manual_num(res_nb, "P2P")
  expect_equal(p01, p0 + p1, tolerance = 1e-7)
  expect_equal(p01 + p2p, 1.0, tolerance = 1e-7)

  res_tb <- run_manual_example(
    c(
      'use "nlswork3.dta", clear',
      "quietly xttobit ln_wage i.union age grade, ul(1.9)",
      "margins, dydx(age grade) predict(xb)",
      "matrix TB = r(b)",
      'display "D_AGE=" TB[1,1]',
      'display "B_AGE=" _b[age]',
      'display "D_GRADE=" TB[1,2]',
      'display "B_GRADE=" _b[grade]'
    ),
    data = "nlswork3"
  )
  expect_identical(res_tb$status, 0L, info = res_tb$output)
  expect_manual_num_approx(res_tb, "D_AGE", manual_num(res_tb, "B_AGE"), tol = 1e-5)
  expect_manual_num_approx(res_tb, "D_GRADE", manual_num(res_tb, "B_GRADE"), tol = 1e-5)

  res_ml <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age",
      "margins",
      "matrix MV = r(V)",
      'display "ML_V11=" MV[1,1]'
    ),
    data = "estatus"
  )
  expect_identical(res_ml$status, 0L, info = res_ml$output)
  expect_true(manual_num(res_ml, "ML_V11") > 0)

  # 4-category xtmlogit estat sd uses exact pair indices (u1,u3) and (u2,u3)
  res_ml4 <- run_manual_example(
    c(
      "clear",
      "set obs 160",
      "set seed 2026",
      "gen int id = ceil(_n / 4)",
      "gen int t = mod(_n - 1, 4) + 1",
      "gen double x = rnormal()",
      "gen double u = rnormal()",
      "gen double z = 0.8 * x + 0.5 * u + rnormal()",
      "gen int y4 = cond(z < -0.7, 1, cond(z < 0.0, 2, cond(z < 0.7, 3, 4)))",
      "xtset id t",
      "quietly xtmlogit y4 x, covariance(unstructured) intpoints(3)",
      "estat sd",
      "matrix E = e(b)",
      "matrix S = r(b)",
      "local k = colsof(E)",
      'display "CORR12_EXP=" E[1,`k\'-2] / sqrt(E[1,`k\'-5] * E[1,`k\'-4])',
      'display "CORR13_EXP=" E[1,`k\'-1] / sqrt(E[1,`k\'-5] * E[1,`k\'-3])',
      'display "CORR23_EXP=" E[1,`k\'] / sqrt(E[1,`k\'-4] * E[1,`k\'-3])',
      'display "CORR12_SD=" S[1,4]',
      'display "CORR13_SD=" S[1,5]',
      'display "CORR23_SD=" S[1,6]'
    ),
    data = NULL
  )
  expect_identical(res_ml4$status, 0L, info = res_ml4$output)
  expect_manual_num_approx(res_ml4, "CORR12_SD", manual_num(res_ml4, "CORR12_EXP"), tol = 1e-6)
  expect_manual_num_approx(res_ml4, "CORR13_SD", manual_num(res_ml4, "CORR13_EXP"), tol = 1e-6)
  expect_manual_num_approx(res_ml4, "CORR23_SD", manual_num(res_ml4, "CORR23_EXP"), tol = 1e-6)
})

test_that("review P0/P1/P2: dates, strict vce(), xtstreg, xtgls, xtdata, list, bootstrap, ur/coint, irf", {
  res <- run_manual_example(
    c(
      'display "W_EQ=" (w(2020w1) == tw(2020w1))',
      'display "H_EQ=" (h(2020h1) == th(2020h1))',
      'display "H2=" h(2020h2)',
      # Strict vce() / option validation
      'use "grunfeld.dta", clear',
      "capture noisily xtreg invest mvalue kstock, re vce(hc2)",
      'display "XTREG_HC2_RC=" _rc',
      "capture noisily xtreg invest mvalue kstock, fe dfabsorb",
      'display "XTREG_DFA_RC=" _rc',
      "capture noisily xtivreg invest (mvalue = kstock), be vce(robust)",
      'display "XTIV_BE_ROB_RC=" _rc',
      "quietly xtivreg invest (mvalue = kstock), re",
      "matrix VO = e(V)",
      'display "XTIV_RE_OIM_V11=" VO[1,1]',
      "quietly xtivreg invest (mvalue = kstock), re vce(robust)",
      "matrix VR = e(V)",
      'display "XTIV_RE_ROB_V11=" VR[1,1]',
      'display "XTIV_RE_NCLUST=" e(N_clust)',
      # xtgee corr(ar 2) requires timevar and works
      "quietly xtgee invest mvalue kstock, corr(ar 2)",
      'display "XTGEE_AR2_CORR=" e(corr)',
      # xtdata, re requires ratio() (check before modifying data so r(198) fires before r(4))
      "capture noisily xtdata invest mvalue, re",
      'display "XTDATA_NORATIO_RC=" _rc',
      # xtgls gap check with and without force
      "drop if company == 1 & year == 1940",
      "capture noisily xtgls invest mvalue kstock, corr(ar1)",
      'display "XTGLS_GAP_RC=" _rc',
      "capture noisily xtgls invest mvalue kstock, corr(ar1) force",
      'display "XTGLS_FORCE_RC=" _rc',
      # xtdata respects data_changed without clear
      "gen double dirty_flag = 1",
      "capture noisily xtdata invest mvalue, re ratio(0.5)",
      'display "XTDATA_DIRTY_RC=" _rc',
      "xtdata invest mvalue, re ratio(0.5) clear",
      "capture confirm variable dirty_flag",
      'display "XTDATA_SUBSET_RC=" _rc',
      # list L.x without timevar errors r(111)
      "clear",
      "set obs 5",
      "gen double x = _n",
      "capture noisily list L.x",
      'display "LIST_NOTS_RC=" _rc',
      # bootstrap idcluster() direct user invocation
      'use "grunfeld.dta", clear',
      "bootstrap, reps(5) seed(42) cluster(company) idcluster(newid): xtreg invest mvalue kstock, fe i(newid)",
      'display "BS_OK=" e(N_reps)',
      # xtunitroot rejects 2 variables with r(103); xtcointtest expands wildcards
      'use "xtcoint.dta", clear',
      "capture noisily xtunitroot llc productivity rddomestic",
      'display "XTUR_EXTRA_RC=" _rc',
      "xtcointtest kao productivity rd*",
      'display "XTCOINT_WILD_NG=" r(N_g)',
      # xttobit and xtstreg reject vce(robust)
      'use "nlswork3.dta", clear',
      "capture noisily xttobit ln_wage age, ul(1.9) vce(robust)",
      'display "XTTOB_ROB_RC=" _rc',
      'use "catheter.dta", clear',
      "xtset patient",
      "capture noisily xtstreg age female, distribution(weibull) vce(robust)",
      'display "XTST_ROB_RC=" _rc',
      # xtstreg offset/nooffset, median, loglogistic mean, margins
      "gen double off0 = 0.5",
      "quietly xtstreg age female, distribution(weibull) offset(off0)",
      "predict xb_off, xb",
      "predict xb_nooff, xb nooffset",
      "gen double d_off = xb_off - xb_nooff",
      "quietly summarize d_off",
      'display "ST_DOFF=" r(mean)',
      "predict med_m, median",
      "quietly summarize med_m",
      'display "ST_MED_MIN=" r(min)',
      "margins",
      "matrix STM = r(V)",
      'display "ST_MARG_V11=" STM[1,1]',
      "quietly xtstreg age female, distribution(loglogistic)",
      "predict m_ll, mean",
      "quietly summarize m_ll",
      'display "ST_LL_MEAN=" r(mean)',
      # xtpoisson, normal vce(robust) & xtheckman vce(robust)
      'use "airacc.dta", clear',
      "quietly xtpoisson i_cnt inprog, exposure(pmiles) normal",
      "matrix PO = e(V)",
      'display "XTP_OIM_V11=" PO[1,1]',
      "quietly xtpoisson i_cnt inprog, exposure(pmiles) normal vce(robust)",
      "matrix PR = e(V)",
      'display "XTP_ROB_V11=" PR[1,1]',
      'display "XTP_VCE=" e(vce)',
      'use "wagework.dta", clear',
      "xtset personid year",
      "quietly xtheckman wage age tenure, select(working = age market) vce(robust)",
      'display "HK_VCE=" e(vce)',
      'display "HK_NCLUST=" e(N_clust)',
      # irf dir / table integration after xtvar
      'use "swedishgov.dta", clear',
      "quietly xtvar expenditure revenues grants",
      "irf create pvar1, step(4)",
      "irf dir",
      "irf table irf, irf(pvar1)",
      'display "IRF_OK=1"'
    ),
    data = c("grunfeld", "xtcoint", "nlswork3", "catheter", "airacc", "wagework", "swedishgov")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "W_EQ", 1, tol = 1e-9)
  expect_manual_num_approx(res, "H_EQ", 1, tol = 1e-9)
  expect_manual_num_approx(res, "H2", (2020 - 1960) * 2 + 1, tol = 1e-9)
  expect_true(manual_num(res, "XTREG_HC2_RC") != 0)
  expect_true(manual_num(res, "XTREG_DFA_RC") != 0)
  expect_true(manual_num(res, "XTIV_BE_ROB_RC") != 0)
  expect_true(abs(manual_num(res, "XTIV_RE_ROB_V11") - manual_num(res, "XTIV_RE_OIM_V11")) > 1e-9)
  expect_manual_num_approx(res, "XTIV_RE_NCLUST", 10, tol = 1e-9)
  expect_identical(manual_tag(res, "XTGEE_AR2_CORR"), "AR 2")
  expect_equal(manual_num(res, "XTGLS_GAP_RC"), 451)
  expect_equal(manual_num(res, "XTGLS_FORCE_RC"), 0)
  expect_equal(manual_num(res, "XTDATA_NORATIO_RC"), 198)
  expect_equal(manual_num(res, "XTDATA_DIRTY_RC"), 4)
  expect_true(manual_num(res, "XTDATA_SUBSET_RC") != 0)
  expect_equal(manual_num(res, "LIST_NOTS_RC"), 111)
  expect_manual_num_approx(res, "BS_OK", 5, tol = 1e-9)
  expect_equal(manual_num(res, "XTUR_EXTRA_RC"), 103)
  expect_true(manual_num(res, "XTCOINT_WILD_NG") > 0)
  expect_equal(manual_num(res, "XTTOB_ROB_RC"), 198)
  expect_equal(manual_num(res, "XTST_ROB_RC"), 198)
  expect_manual_num_approx(res, "ST_DOFF", 0.5, tol = 1e-9)
  expect_true(manual_num(res, "ST_MED_MIN") > 0)
  expect_true(manual_num(res, "ST_MARG_V11") > 0)
  ll_mean <- manual_num(res, "ST_LL_MEAN")
  expect_true(is.na(ll_mean) || is.finite(ll_mean))
  expect_true(abs(manual_num(res, "XTP_ROB_V11") - manual_num(res, "XTP_OIM_V11")) > 1e-9)
  expect_identical(manual_tag(res, "XTP_VCE"), "robust")
  expect_identical(manual_tag(res, "HK_VCE"), "robust")
  expect_true(manual_num(res, "HK_NCLUST") > 0)
  expect_manual_num_approx(res, "IRF_OK", 1, tol = 1e-9)
})
