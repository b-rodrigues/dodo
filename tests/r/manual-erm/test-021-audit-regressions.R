# Targeted regression tests for ERM code audit fixes

test_that("audit 021a: fix(), base(), expressions, and 2-endog partial fixing match analytical ASF", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "set seed 20261229",
      "generate double hsgpa0 = 2.8",
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      "predict double p_fix, fix(hsgpa)",
      "predict double p_noasf, fixedasf",
      "predict double p_base3, base(hsgpa=3)",
      "predict double p_bexpr, base(hsgpa=(hsgpa+0.5))",
      "predict double p_bvar, base(hsgpa=hsgpa0)",
      "predict double xb_g, xb",
      "predict double xb_h, equation(hsgpa) xb",
      "matrix b = e(b)",
      'scalar vh = el(b, 1, colnumb(b, "/:var(e.hsgpa)"))',
      'scalar ch = el(b, 1, colnumb(b, "/:corr(e.hsgpa, e.gpa)"))',
      'scalar vg = el(b, 1, colnumb(b, "/:var(e.gpa)"))',
      "scalar lam = ch * sqrt(vg / vh)",
      "generate double exp_b3 = xb_g + lam * (3 - xb_h)",
      "generate double exp_bexpr = xb_g + lam * (hsgpa + 0.5 - xb_h)",
      "generate double exp_bvar = xb_g + lam * (hsgpa0 - xb_h)",
      "generate double d_fix = abs(p_fix - p_noasf)",
      "generate double d_b3 = abs(p_base3 - exp_b3)",
      "generate double d_bexpr = abs(p_bexpr - exp_bexpr)",
      "generate double d_bvar = abs(p_bvar - exp_bvar)",
      "summarize d_fix",
      'display "D_FIX=" %16.10g r(max)',
      "summarize d_b3",
      'display "D_B3=" %16.10g r(max)',
      "summarize d_bexpr",
      'display "D_BEXPR=" %16.10g r(max)',
      "summarize d_bvar",
      'display "D_BVAR=" %16.10g r(max)',
      # Two endogenous covariates: fix(hsgpa) must still condition on second endog var w2
      "generate double w2 = 0.5 * income + 0.7 * gpa + rnormal()",
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) endogenous(w2 = income)",
      "predict double p2_fix1, fix(hsgpa)",
      "predict double p2_noasf, fixedasf",
      "predict double xb2_g, xb",
      "predict double xb2_w, equation(w2) xb",
      "matrix b2 = e(b)",
      'scalar vw = el(b2, 1, colnumb(b2, "/:var(e.w2)"))',
      'scalar cw = el(b2, 1, colnumb(b2, "/:corr(e.w2, e.gpa)"))',
      'scalar vg2 = el(b2, 1, colnumb(b2, "/:var(e.gpa)"))',
      "generate double exp_p2 = xb2_g + (cw * sqrt(vg2 / vw)) * (w2 - xb2_w)",
      "generate double d_p2_exp = abs(p2_fix1 - exp_p2)",
      "generate double d_p2_noasf = abs(p2_fix1 - p2_noasf)",
      "summarize d_p2_exp",
      'display "D_P2_EXP=" %16.10g r(max)',
      "summarize d_p2_noasf",
      'display "D_P2_NOASF=" %16.10g r(max)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "D_FIX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "D_B3", 0, tol = 1e-9)
  expect_manual_num_approx(res, "D_BEXPR", 0, tol = 1e-9)
  expect_manual_num_approx(res, "D_BVAR", 0, tol = 1e-9)
  expect_manual_num_approx(res, "D_P2_EXP", 0, tol = 1e-9)
  expect_true(manual_num(res, "D_P2_NOASF") > 1e-3)
})

test_that("audit 021b: margins dydx(), strict option errors, and duplicate main-RHS dedup", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      'scalar k_auto = e(k)',
      'scalar ll_auto = e(ll)',
      'scalar b_h_auto = _b[gpa:hsgpa]',
      'scalar se_h_auto = _se[gpa:hsgpa]',
      'scalar chi2_auto = e(chi2)',
      "margins, dydx(income)",
      "matrix mb = r(b)",
      'display "DYDX_INC=" %16.10g el(mb, 1, 1)',
      'display "B_INC=" %16.10g _b[gpa:income]',
      "margins, dydx(hsgpa)",
      "matrix mb2 = r(b)",
      'display "DYDX_HS=" %16.10g el(mb2, 1, 1)',
      'display "B_HS=" %16.10g _b[gpa:hsgpa]',
      "capture margins, badopt",
      'display "RC_MBAD=" _rc',
      "capture margins, eyex(income)",
      'display "RC_EYEX=" _rc',
      "capture eregress, badopt",
      'display "RC_RBAD=" _rc',
      # Duplicate main RHS variable without nomain
      "eregress gpa hsgpa income, endogenous(hsgpa = income i.hscomp)",
      'display "DIFF_K=" %12.0f abs(e(k) - k_auto)',
      'display "DIFF_LL=" %16.10g abs(e(ll) - ll_auto)',
      'display "DIFF_BH=" %16.10g abs(_b[gpa:hsgpa] - b_h_auto)',
      'display "DIFF_SEH=" %16.10g abs(_se[gpa:hsgpa] - se_h_auto)',
      'display "DIFF_CHI2=" %16.10g abs(e(chi2) - chi2_auto)',
      # estat teffects unknown option & eprobit dydx
      "eprobit graduate income hsgpa, entreat(program = income i.roommate)",
      "capture estat teffects, badopt",
      'display "RC_TBAD=" _rc',
      "margins, dydx(income)",
      "matrix mpb = r(b)",
      'display "DYDX_PROB=" %16.10g el(mpb, 1, 1)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "DYDX_INC", manual_num(res, "B_INC"), tol = 1e-6)
  expect_manual_num_approx(res, "DYDX_HS", manual_num(res, "B_HS"), tol = 1e-6)
  expect_equal(manual_num(res, "RC_MBAD"), 198)
  expect_equal(manual_num(res, "RC_EYEX"), 198)
  expect_equal(manual_num(res, "RC_RBAD"), 198)
  expect_equal(manual_num(res, "RC_TBAD"), 198)
  expect_equal(manual_num(res, "DIFF_K"), 0)
  expect_manual_num_approx(res, "DIFF_LL", 0, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_BH", 0, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_SEH", 0, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_CHI2", 0, tol = 5e-3)
  expect_true(is.finite(manual_num(res, "DYDX_PROB")) && abs(manual_num(res, "DYDX_PROB")) > 1e-5)
})

test_that("audit 021c: eoprobit nocutsinteract, censored tobitselect ASF, and constraints/e() contract", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      # Ordinal outcome for eoprobit + entreat(..., nocutsinteract)
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "eoprobit gpa_cat income, entreat(program = income i.roommate, nocutsinteract)",
      'display "EO_RANK=" %12.0f e(rank)',
      'display "EO_K=" %12.0f e(k)',
      "matrix eo_b = e(b)",
      'display "EO_CUT1_IDX=" %12.0f colnumb(eo_b, "/gpa_cat:cut1")',
      'display "EO_CUT2_IDX=" %12.0f colnumb(eo_b, "/gpa_cat:cut2")',
      'display "EO_SE_CUT1=" %16.10g _se[/gpa_cat:cut1]',
      # Censored tobitselect(..., main) ASF must use truncated normal on censored rows
      "set seed 20261229",
      "generate double sel_t = cond(graduate == 1, max(0.1, gpa + rnormal()), 0)",
      "eregress gpa income, tobitselect(sel_t = income i.roommate i.program, ll(0) main)",
      "predict double pt_asf",
      "predict double pt_xb, xb",
      "predict double pt_mu_s, equation(sel_t) xb",
      "matrix tb = e(b)",
      'scalar vs = el(tb, 1, colnumb(tb, "/:var(e.sel_t)"))',
      'scalar vg = el(tb, 1, colnumb(tb, "/:var(e.gpa)"))',
      'scalar r_sg = el(tb, 1, colnumb(tb, "/:corr(e.sel_t, e.gpa)"))',
      "scalar sd_s = sqrt(vs)",
      "scalar lam_t = r_sg * sqrt(vg / vs)",
      "generate double z_c = -pt_mu_s / sd_s",
      "generate double exp_cens = pt_xb + lam_t * (-sd_s * normalden(z_c) / normal(z_c))",
      "generate double pt_wrong = pt_xb + lam_t * (0 - pt_mu_s)",
      "generate double d_cens = abs(pt_asf - exp_cens) if sel_t == 0",
      "generate double d_wrong = abs(pt_asf - pt_wrong) if sel_t == 0",
      "summarize d_cens",
      'display "D_CENS=" %16.10g r(max)',
      "summarize d_wrong",
      'display "D_WRONG=" %16.10g r(max)',
      # Cross-equation constraint, e(Cns), e(ilog), e(gradient), and error codes
      "constraint define 1 [gpa]income = [hsgpa]income",
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) constraints(1)",
      'display "EQ_CNS_DIFF=" %16.10g abs(_b[gpa:income] - _b[hsgpa:income])',
      'display "CNS_ROWS=" %12.0f rowsof(e(Cns))',
      'display "CNS_K=" %12.0f e(k)',
      'display "ILOG_COLS=" %12.0f colsof(e(ilog))',
      'display "GRAD_COLS=" %12.0f colsof(e(gradient))',
      'display "E_TITLE=" e(title)',
      'display "E_ML=" e(ml_method)',
      'display "E_TECH=" e(technique)',
      'display "E_KEQ=" %12.0f e(k_eq)',
      'display "E_KEQ_MOD=" %12.0f e(k_eq_model)',
      'display "E_KAUX=" %12.0f e(k_aux)',
      "constraint define 2 [gpa]nosuch = 0",
      "capture eregress gpa income, endogenous(hsgpa = income i.hscomp) constraints(2)",
      'display "RC_CNS_BAD=" _rc',
      "constraint define 3 [var(e.gpa)]_cons = 1",
      "capture eregress gpa income, endogenous(hsgpa = income i.hscomp) constraints(3)",
      'display "RC_CNS_VAR=" _rc',
      "capture eregress gpa income, endogenous(hsgpa = income i.hscomp) constraints(99)",
      'display "RC_CNS_MISS=" _rc'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EO_RANK"), manual_num(res, "EO_K"))
  expect_true(manual_num(res, "EO_CUT1_IDX") > 0)
  expect_true(manual_num(res, "EO_CUT2_IDX") > 0)
  expect_true(is.finite(manual_num(res, "EO_SE_CUT1")) && manual_num(res, "EO_SE_CUT1") > 0)
  expect_manual_num_approx(res, "D_CENS", 0, tol = 1e-8)
  expect_true(manual_num(res, "D_WRONG") > 1e-3)
  expect_manual_num_approx(res, "EQ_CNS_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "CNS_ROWS"), 1)
  expect_true(manual_num(res, "ILOG_COLS") >= 1)
  expect_equal(manual_num(res, "GRAD_COLS"), manual_num(res, "CNS_K"))
  expect_equal(manual_tag(res, "E_ML"), "gf0")
  expect_equal(manual_tag(res, "E_TECH"), "bfgs")
  expect_true(manual_num(res, "E_KEQ") >= 2)
  expect_equal(manual_num(res, "E_KEQ_MOD"), 2)
  expect_true(manual_num(res, "E_KAUX") >= 2)
  expect_equal(manual_num(res, "RC_CNS_BAD"), 198)
  expect_equal(manual_num(res, "RC_CNS_VAR"), 198)
  expect_equal(manual_num(res, "RC_CNS_MISS"), 111)
})

test_that("audit 021d: stale state reset, .ster round-trip, eintreg/triangular checks, margins combos", {
  ster_path <- tempfile(fileext = ".ster")
  on.exit(unlink(ster_path), add = TRUE)
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      "predict double p_pre",
      "summarize p_pre",
      "scalar p_pre_mean = r(mean)",
      sprintf('estimates save "%s", replace', ster_path),
      # Non-ERM estimator invalidates ERM replay
      "regress gpa income",
      "capture eregress",
      'display "RC_STALE_REG=" _rc',
      # ereturn clear invalidates ERM replay and predict
      "ereturn clear",
      "capture eregress",
      'display "RC_STALE_CLR=" _rc',
      # .ster reload restores ERM replay, predict, and margins
      sprintf('estimates use "%s"', ster_path),
      "eregress",
      "predict double p_post",
      "generate double d_ster = abs(p_post - p_pre)",
      "summarize d_ster",
      'display "D_STER=" %16.10g r(max)',
      "capture margins",
      'display "RC_STER_ESAMP=" _rc',
      "margins, noesample",
      'display "STER_M=" %16.10g el(r(b), 1, 1)',
      'display "STER_M_DIFF=" %16.10g abs(el(r(b), 1, 1) - p_pre_mean)',
      # eintreg / triangularization checks
      "generate double gl_t = gpa - 0.1",
      "generate double gu_t = gpa + 0.1",
      "capture eintreg gl_t gu_t income, endogenous(hsgpa = gl_t)",
      'display "RC_INT_L=" _rc',
      "capture eintreg gl_t gu_t income, endogenous(hsgpa = gu_t)",
      'display "RC_INT_U=" _rc',
      "capture eregress gpa income, endogenous(hsgpa = income) endogenous(hsgpa = i.hscomp)",
      'display "RC_DUP_AUX=" _rc',
      "capture eregress gpa income, endogenous(gpa = income)",
      'display "RC_MAIN_DUP=" _rc',
      "generate double badl = gpa + 1",
      "generate double badu = gpa - 1",
      "capture eintreg badl badu income",
      'display "RC_INT_ORD=" _rc',
      # margins combinations & predict(mean target(...))
      "eregress gpa income i.roommate i.program, endogenous(hsgpa = income i.hscomp)",
      "margins roommate, at(income=(3 5))",
      'display "M_AT_COLS=" %12.0f colsof(r(b))',
      "margins, predict(xb) predict(mean)",
      'display "M_PR_COLS=" %12.0f colsof(r(b))',
      "margins roommate program",
      'display "M_MV_COLS=" %12.0f colsof(r(b))',
      "predict double pt3, mean target(hsgpa=3)",
      "summarize pt3 if e(sample)",
      'scalar pt3_mean = r(mean)',
      "margins, predict(mean target(hsgpa=3))",
      'display "M_TGT_DIFF=" %16.10g abs(el(r(b), 1, 1) - pt3_mean)',
      "margins, predict(mean)",
      'display "M_TGT_VS_DEF=" %16.10g abs(el(r(b), 1, 1) - pt3_mean)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_STALE_REG"), 301)
  expect_equal(manual_num(res, "RC_STALE_CLR"), 301)
  expect_manual_num_approx(res, "D_STER", 0, tol = 1e-10)
  expect_equal(manual_num(res, "RC_STER_ESAMP"), 2000)
  expect_true(is.finite(manual_num(res, "STER_M")))
  expect_manual_num_approx(res, "STER_M_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "RC_INT_L"), 459)
  expect_equal(manual_num(res, "RC_INT_U"), 459)
  expect_equal(manual_num(res, "RC_DUP_AUX"), 198)
  expect_equal(manual_num(res, "RC_MAIN_DUP"), 459)
  expect_equal(manual_num(res, "RC_INT_ORD"), 459)
  expect_equal(manual_num(res, "M_AT_COLS"), 4)
  expect_equal(manual_num(res, "M_PR_COLS"), 2)
  expect_true(manual_num(res, "M_MV_COLS") >= 4)
  expect_manual_num_approx(res, "M_TGT_DIFF", 0, tol = 1e-8)
  expect_true(manual_num(res, "M_TGT_VS_DEF") > 1e-3)
})

test_that("audit 021e: weights, povariance rejection, RHS ranges/wildcards, and missing propagation", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "keep in 1/200",
      "generate double w = 1 + mod(_n, 3)",
      "generate int fw = 1 + mod(_n, 2)",
      # [pw=w*2] expression
      "eregress gpa income [pw=w*2]",
      'display "PW_TYPE=" e(wtype)',
      'display "PW_EXP=" e(wexp)',
      # [fw=fw] matches expanded dataset for N, ll, b, V_oim, V_opg
      "eregress gpa income [fw=fw], vce(oim)",
      'scalar fw_n = e(N)',
      'scalar fw_ll = e(ll)',
      'scalar fw_b = _b[gpa:income]',
      'scalar fw_se = _se[gpa:income]',
      "eregress gpa income [fw=fw], vce(opg)",
      'scalar fw_se_opg = _se[gpa:income]',
      "preserve",
      "expand fw",
      "eregress gpa income, vce(oim)",
      'display "FW_DN=" %12.0f abs(e(N) - fw_n)',
      'display "FW_DLL=" %16.10g abs(e(ll) - fw_ll)',
      'display "FW_DB=" %16.10g abs(_b[gpa:income] - fw_b)',
      'display "FW_DSE=" %16.10g abs(_se[gpa:income] - fw_se)',
      "eregress gpa income, vce(opg)",
      'display "FW_DSE_OPG=" %16.10g abs(_se[gpa:income] - fw_se_opg)',
      "restore",
      # Reject aweight & xt* weights
      "capture eregress gpa income [aw=w]",
      'display "RC_AW=" _rc',
      # Reject povariance on eprobit / eoprobit
      "capture eprobit graduate income, entreat(program = income, povariance)",
      'display "RC_POV_EP=" _rc',
      "capture eprobit graduate income, extreat(program, povariance)",
      'display "RC_POV_EXT=" _rc',
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "capture eoprobit gpa_cat income, endogenous(hscomp = income, probit povariance)",
      'display "RC_POV_EO=" _rc',
      # RHS range and wildcard expansion
      "generate double xv1 = income",
      "generate double xv2 = hsgpa",
      "eregress gpa xv1 xv2",
      'scalar ll_exp = e(ll)',
      "eregress gpa xv1-xv2",
      'display "D_RANGE=" %16.10g abs(e(ll) - ll_exp)',
      "eregress gpa xv*",
      'display "D_WILD=" %16.10g abs(e(ll) - ll_exp)',
      # Missing offset and missing PO regime propagate to missing predict
      "generate double offv = 0.05",
      "eregress gpa income, offset(offv)",
      "replace offv = . in 1",
      "predict double p_moff",
      'display "MOFF_MISS=" %12.0f missing(p_moff[1])',
      "eregress gpa income, extreat(program, povariance)",
      "replace program = . in 1",
      "predict double p_mpo",
      'display "MPO_MISS=" %12.0f missing(p_mpo[1])',
      # xt* rejects weights
      'use "class10re.dta", clear',
      "xtset collegeid",
      "generate double w = 1",
      "capture xteregress gpa income [pw=w]",
      'display "RC_XTWT=" _rc'
    ),
    data = c("class10", "class10re")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "PW_TYPE"), "pweight")
  expect_equal(manual_tag(res, "PW_EXP"), "= w*2")
  expect_equal(manual_num(res, "FW_DN"), 0)
  expect_manual_num_approx(res, "FW_DLL", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FW_DB", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FW_DSE", 0, tol = 1e-5)
  expect_manual_num_approx(res, "FW_DSE_OPG", 0, tol = 1e-5)
  expect_equal(manual_num(res, "RC_AW"), 101)
  expect_equal(manual_num(res, "RC_XTWT"), 101)
  expect_equal(manual_num(res, "RC_POV_EP"), 198)
  expect_equal(manual_num(res, "RC_POV_EXT"), 198)
  expect_equal(manual_num(res, "RC_POV_EO"), 198)
  expect_manual_num_approx(res, "D_RANGE", 0, tol = 1e-8)
  expect_manual_num_approx(res, "D_WILD", 0, tol = 1e-8)
  expect_equal(manual_num(res, "MOFF_MISS"), 1)
  expect_equal(manual_num(res, "MPO_MISS"), 1)
})
