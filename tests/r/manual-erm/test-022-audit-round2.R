# Targeted regression tests for ERM audit round-2 fixes

test_that("audit 022a: eprobit/eoprobit .ster round-trip and no stale ERM leak into non-ERM .ster", {
  ep_ster <- tempfile(fileext = ".ster")
  eo_ster <- tempfile(fileext = ".ster")
  ols_ster <- tempfile(fileext = ".ster")
  on.exit(unlink(c(ep_ster, eo_ster, ols_ster)), add = TRUE)

  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      # eprobit save/use + replay + predict + margins, noesample + test + estimates table
      "eprobit graduate income hsgpa, entreat(program = income i.roommate)",
      "predict double ep_pre",
      "summarize ep_pre",
      "scalar ep_pre_mean = r(mean)",
      sprintf('estimates save "%s", replace', ep_ster),
      "estimates store ep_mod",
      # Stale ERM must NOT leak into subsequent OLS .ster save
      "regress gpa income",
      sprintf('estimates save "%s", replace', ols_ster),
      "ereturn clear",
      sprintf('estimates use "%s"', ols_ster),
      'display "OLS_CMD=" e(cmd)',
      "capture eprobit",
      'display "RC_OLS_EP=" _rc',
      # Restore eprobit from .ster
      sprintf('estimates use "%s"', ep_ster),
      "eprobit",
      "predict double ep_post",
      "generate double d_ep = abs(ep_post - ep_pre)",
      "summarize d_ep",
      'display "D_EP=" %16.10g r(max)',
      "margins, noesample",
      'display "EP_M_DIFF=" %16.10g abs(el(r(b), 1, 1) - ep_pre_mean)',
      "test [graduate]c.income#0.program = 0",
      'display "EP_TEST_CHI2=" %16.10g r(chi2)',
      "estimates table ep_mod",
      # eoprobit save/use + replay + predict + margins, noesample
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "eoprobit gpa_cat income hsgpa, entreat(program = income i.roommate)",
      "predict double eo_pre, mean",
      "summarize eo_pre",
      "scalar eo_pre_mean = r(mean)",
      sprintf('estimates save "%s", replace', eo_ster),
      "ereturn clear",
      sprintf('estimates use "%s"', eo_ster),
      "eoprobit",
      "predict double eo_post, mean",
      "generate double d_eo = abs(eo_post - eo_pre)",
      "summarize d_eo",
      'display "D_EO=" %16.10g r(max)',
      "margins, predict(mean) noesample",
      'display "EO_M_DIFF=" %16.10g abs(el(r(b), 1, 1) - eo_pre_mean)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "OLS_CMD"), "regress")
  expect_equal(manual_num(res, "RC_OLS_EP"), 301)
  expect_manual_num_approx(res, "D_EP", 0, tol = 1e-10)
  expect_manual_num_approx(res, "EP_M_DIFF", 0, tol = 1e-8)
  expect_true(is.finite(manual_num(res, "EP_TEST_CHI2")) && manual_num(res, "EP_TEST_CHI2") >= 0)
  expect_manual_num_approx(res, "D_EO", 0, tol = 1e-10)
  expect_manual_num_approx(res, "EO_M_DIFF", 0, tol = 1e-8)
})

test_that("audit 022b: post-estimates use safety, column rebinding, and missing covariate error", {
  er_ster <- tempfile(fileext = ".ster")
  on.exit(unlink(er_ster), add = TRUE)

  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) entreat(program = income i.roommate)",
      "predict double er_pre",
      sprintf('estimates save "%s", replace', er_ster),
      "preserve",
      "keep in 1/20",
      "keep gpa income hsgpa hscomp program roommate er_pre",
      "order roommate program hscomp hsgpa income gpa er_pre",
      "ereturn clear",
      sprintf('estimates use "%s"', er_ster),
      "predict double er_post",
      "generate double d_rebind = abs(er_post - er_pre)",
      "summarize d_rebind",
      'display "D_REBIND=" %16.10g r(max)',
      "margins hscomp, noesample",
      'display "REBIND_MCOLS=" %12.0f colsof(r(b))',
      "capture estat summarize",
      'display "RC_ESUM=" _rc',
      "capture estat teffects",
      'display "RC_ETEF=" _rc',
      "capture predict double bad_sc*, scores",
      'display "RC_SC_STER=" _rc',
      # Dropping a required covariate returns r(111) instead of panicking or reading wrong col
      "drop hsgpa",
      "capture predict double bad_p",
      'display "RC_MISS_COV=" _rc',
      "restore"
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "D_REBIND", 0, tol = 1e-10)
  expect_equal(manual_num(res, "REBIND_MCOLS"), 3)
  expect_equal(manual_num(res, "RC_ESUM"), 2000)
  expect_equal(manual_num(res, "RC_ETEF"), 2000)
  expect_equal(manual_num(res, "RC_SC_STER"), 2000)
  expect_equal(manual_num(res, "RC_MISS_COV"), 111)
})

test_that("audit 022c: margins dydx(*), cutpoint-only treatment factor, dydx + contrasts, and r. combos", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income hsgpa, endogenous(hsgpa = income i.hscomp)",
      "margins, dydx(income)",
      'scalar d_inc = el(r(b), 1, 1)',
      "margins, dydx(hsgpa)",
      'scalar d_hsg = el(r(b), 1, 1)',
      "margins, dydx(*)",
      'display "DYDX_STAR_COLS=" %12.0f colsof(r(b))',
      'display "DYDX_STAR_D1=" %16.10g abs(el(r(b), 1, 1) - d_inc)',
      'display "DYDX_STAR_D2=" %16.10g abs(el(r(b), 1, 2) - d_hsg)',
      'display "DYDX_STAR_B3=" %16.10g abs(el(r(b), 1, 3))',
      'display "DYDX_STAR_B4=" %16.10g abs(el(r(b), 1, 4))',
      'display "DYDX_STAR_V3=" %16.10g abs(el(r(V), 3, 3))',
      'display "DYDX_STAR_V4=" %16.10g abs(el(r(V), 4, 4))',
      "margins, dydx(_all)",
      'display "DYDX_ALL_COLS=" %12.0f colsof(r(b))',
      # Cutpoint-only eoprobit treatment must classify as factor in dydx(program)
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "eoprobit gpa_cat, entreat(program = income i.roommate)",
      "margins r.program, predict(mean)",
      'scalar eo_rprog = el(r(b), 1, 1)',
      "margins, dydx(program) predict(mean)",
      'display "EO_DYDX_DIFF=" %16.10g abs(el(r(b), 1, 1) - eo_rprog)',
      # dydx() combined with contrast(at(r)) on eprobit
      "eprobit graduate income hsgpa i.roommate i.program, endogenous(hsgpa = income i.hscomp)",
      "margins, dydx(income) at(hsgpa=2)",
      'scalar dx_at2 = el(r(b), 1, 1)',
      "margins, dydx(income) at(hsgpa=4)",
      'scalar dx_at4 = el(r(b), 1, 1)',
      "margins, dydx(income) at(hsgpa=(2 4)) contrast(at(r))",
      'display "DX_CAT_DIFF=" %16.10g abs(el(r(b), 1, 1) - (dx_at4 - dx_at2))',
      "capture margins, dydx(i.roommate) at(hsgpa=(2 4)) contrast(at(r))",
      'display "RC_DX_FAC_C=" _rc',
      # Multi-variable r. contrast: margins r.roommate program
      "margins r.roommate, at(program=0)",
      'scalar r_rm_p0 = el(r(b), 1, 1)',
      "margins r.roommate, at(program=1)",
      'scalar r_rm_p1 = el(r(b), 1, 1)',
      "margins r.roommate program",
      'display "R_MULTI_COLS=" %12.0f colsof(r(b))',
      'display "R_MULTI_D0=" %16.10g abs(el(r(b), 1, 1) - r_rm_p0)',
      'display "R_MULTI_D1=" %16.10g abs(el(r(b), 1, 2) - r_rm_p1)',
      "capture margins r.roommate r.program",
      'display "RC_TWO_R=" _rc'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "DYDX_STAR_COLS"), 4)
  expect_manual_num_approx(res, "DYDX_STAR_D1", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DYDX_STAR_D2", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DYDX_STAR_B3", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DYDX_STAR_B4", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DYDX_STAR_V3", 0, tol = 1e-12)
  expect_manual_num_approx(res, "DYDX_STAR_V4", 0, tol = 1e-12)
  expect_equal(manual_num(res, "DYDX_ALL_COLS"), 4)
  expect_manual_num_approx(res, "EO_DYDX_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DX_CAT_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "RC_DX_FAC_C"), 198)
  expect_equal(manual_num(res, "R_MULTI_COLS"), 2)
  expect_manual_num_approx(res, "R_MULTI_D0", 0, tol = 1e-8)
  expect_manual_num_approx(res, "R_MULTI_D1", 0, tol = 1e-8)
  expect_equal(manual_num(res, "RC_TWO_R"), 198)
})

test_that("audit 022d: fweight unconditional VCE and obs headers match expanded data", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "keep in 1/200",
      "generate int fw = 1 + mod(_n, 3)",
      "eregress gpa income [fw=fw], entreat(program = income i.roommate) vce(robust)",
      "summarize fw if e(sample) & program == 1",
      'scalar exp_subpop = r(sum)',
      "estat teffects, ate",
      'scalar te_b = el(r(b), 1, 1)',
      'scalar te_v = el(r(V), 1, 1)',
      "estat teffects, atet",
      'display "ATET_FW_HDR_OK=" 1',
      "margins, vce(unconditional)",
      'scalar mg_n = r(N)',
      'scalar mg_b = el(r(b), 1, 1)',
      'scalar mg_v = el(r(V), 1, 1)',
      "preserve",
      "expand fw",
      "eregress gpa income, entreat(program = income i.roommate) vce(robust)",
      "estat teffects, ate",
      'display "TE_DB=" %16.10g abs(el(r(b), 1, 1) - te_b)',
      'display "TE_DV=" %16.10g abs(el(r(V), 1, 1) - te_v)',
      "margins, vce(unconditional)",
      'display "MG_DN=" %12.0f abs(r(N) - mg_n)',
      'display "MG_DB=" %16.10g abs(el(r(b), 1, 1) - mg_b)',
      'display "MG_DV=" %16.10g abs(el(r(V), 1, 1) - mg_v)',
      "restore",
      'display "EXP_SUB=" %12.0f exp_subpop'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "TE_DB", 0, tol = 1e-6)
  expect_manual_num_approx(res, "TE_DV", 0, tol = 1e-5)
  expect_equal(manual_num(res, "MG_DN"), 0)
  expect_manual_num_approx(res, "MG_DB", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MG_DV", 0, tol = 1e-5)
  exp_sub_fmt <- format(manual_num(res, "EXP_SUB"), big.mark = ",", scientific = FALSE, trim = TRUE)
  expect_manual_output_match(res, paste0("Subpop\\. no\\. obs =\\s+", exp_sub_fmt))
})

test_that("audit 022e: constraint parser, scores qualifiers/arity, i.wild*, and nomain without nointeract", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "generate double x1e = income",
      # Var ending in digit+e with subtraction and scientific-notation RHS
      "constraint define 1 [gpa]x1e - [hsgpa]x1e = 0",
      "eregress gpa x1e, endogenous(hsgpa = x1e i.hscomp) constraints(1)",
      'display "C_X1E_DIFF=" %16.10g abs(_b[gpa:x1e] - _b[hsgpa:x1e])',
      "constraint define 2 [gpa]x1e = 1e-2",
      "eregress gpa x1e, endogenous(hsgpa = x1e i.hscomp) constraints(2)",
      'display "C_SCI_DIFF=" %16.10g abs(_b[gpa:x1e] - 0.01)',
      "constraint define 3 [#1]x1e = [#2]x1e",
      "eregress gpa x1e, endogenous(hsgpa = x1e i.hscomp) constraints(3)",
      'display "C_EQNUM_DIFF=" %16.10g abs(_b[gpa:x1e] - _b[hsgpa:x1e])',
      # Reversed interaction order in constraint()
      "constraint define 4 [gpa]1.roommate#c.income = 0.02",
      "eregress gpa c.income#i.roommate, endogenous(hsgpa = income i.hscomp) constraints(4)",
      'display "C_REV_DIFF=" %16.10g abs(_b[gpa:c.income#1.roommate] - 0.02)',
      # predict ..., scores qualifiers and arity checks
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)",
      "capture predict double only1, scores",
      'display "RC_SC_FEW=" _rc',
      "capture predict double s1 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11, scores",
      'display "RC_SC_MANY=" _rc',
      "predict double sc_if* if program == 1 in 1/200, scores",
      "summarize sc_if1",
      'display "SC_IF_N=" %12.0f r(N)',
      "count if e(sample) & program == 1 & _n <= 200",
      'display "SC_EXP_N=" %12.0f r(N)',
      # Factor-prefixed RHS wildcard
      "generate byte ff1 = roommate",
      "generate byte ff2 = hscomp",
      "eregress gpa i.ff1 i.ff2",
      'scalar ll_ff = e(ll)',
      "eregress gpa i.ff*",
      'display "D_I_WILD=" %16.10g abs(e(ll) - ll_ff)',
      # entreat(..., nomain) without nointeract: interacted slopes + single shared _cons / shared cuts
      "eregress gpa income, entreat(program = income i.roommate, nomain)",
      "matrix bn = e(b)",
      'display "NM_CONS=" %12.0f colnumb(bn, "gpa:_cons")',
      'display "NM_T0=" %12.0f colnumb(bn, "gpa:0.program")',
      'display "NM_T1=" %12.0f colnumb(bn, "gpa:1.program")',
      'display "NM_SL0=" %12.0f colnumb(bn, "gpa:c.income#0.program")',
      'display "NM_SL1=" %12.0f colnumb(bn, "gpa:c.income#1.program")',
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "eoprobit gpa_cat income, entreat(program = income i.roommate, nomain)",
      "matrix beo = e(b)",
      'display "NMEO_CUT1=" %12.0f colnumb(beo, "/gpa_cat:cut1")',
      'display "NMEO_SL0=" %12.0f colnumb(beo, "gpa_cat:c.income#0.program")',
      'display "NMEO_SL1=" %12.0f colnumb(beo, "gpa_cat:c.income#1.program")'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "C_X1E_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "C_SCI_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "C_EQNUM_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "C_REV_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "RC_SC_FEW"), 102)
  expect_equal(manual_num(res, "RC_SC_MANY"), 103)
  expect_equal(manual_num(res, "SC_IF_N"), manual_num(res, "SC_EXP_N"))
  expect_manual_num_approx(res, "D_I_WILD", 0, tol = 1e-8)
  expect_true(manual_num(res, "NM_CONS") > 0)
  expect_true(is.na(manual_num(res, "NM_T0")) || manual_num(res, "NM_T0") == 0)
  expect_true(is.na(manual_num(res, "NM_T1")) || manual_num(res, "NM_T1") == 0)
  expect_true(manual_num(res, "NM_SL0") > 0)
  expect_true(manual_num(res, "NM_SL1") > 0)
  expect_true(manual_num(res, "NMEO_CUT1") > 0)
  expect_true(manual_num(res, "NMEO_SL0") > 0)
  expect_true(manual_num(res, "NMEO_SL1") > 0)
})

test_that("audit 022f: _rmcoll collinearity, dydx(*) excluded instruments, cut2+ constraints, and noesample+unconditional", {
  eo_c2_ster <- tempfile(fileext = ".ster")
  on.exit(unlink(eo_c2_ster), add = TRUE)

  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      # 1. Collinear covariates in both main and auxiliary equations
      "eregress gpa income hsgpa, endogenous(hsgpa = income i.hscomp)",
      "scalar cl_ll = e(ll)",
      "scalar cl_df = e(df_m)",
      "scalar cl_chi2 = e(chi2)",
      "scalar cl_b_inc = _b[gpa:income]",
      "scalar cl_se_inc = _se[gpa:income]",
      "scalar cl_b_hs = _b[hsgpa:income]",
      "generate double inc2 = 2 * income",
      "generate double zconst = 5",
      "eregress gpa income inc2 zconst hsgpa, endogenous(hsgpa = income inc2 zconst i.hscomp)",
      'display "COL_DLL=" %16.10g abs(e(ll) - cl_ll)',
      'display "COL_DFM=" %12.0f e(df_m)',
      'display "COL_DCHI2=" %16.10g abs(e(chi2) - cl_chi2)',
      'display "COL_DB_INC=" %16.10g abs(_b[gpa:income] - cl_b_inc)',
      'display "COL_DSE_INC=" %16.10g abs(_se[gpa:income] - cl_se_inc)',
      'display "COL_DB_HS=" %16.10g abs(_b[hsgpa:income] - cl_b_hs)',
      'display "COL_B_INC2=" %16.10g abs(_b[gpa:inc2])',
      'display "COL_SE_INC2=" %16.10g abs(_se[gpa:inc2])',
      'display "COL_B_ZC=" %16.10g abs(_b[gpa:zconst])',
      'display "COL_SE_ZC=" %16.10g abs(_se[gpa:zconst])',
      'display "COL_HB_INC2=" %16.10g abs(_b[hsgpa:inc2])',
      'display "COL_HSE_INC2=" %16.10g abs(_se[hsgpa:inc2])',
      'display "COL_HB_ZC=" %16.10g abs(_b[hsgpa:zconst])',
      'display "COL_HSE_ZC=" %16.10g abs(_se[hsgpa:zconst])',
      "matrix vc = e(V)",
      'scalar idx_m_inc2 = colnumb(vc, "gpa:inc2")',
      'scalar idx_h_zc = colnumb(vc, "hsgpa:zconst")',
      'scalar max_om_v = 0',
      "forvalues j = 1/`=colsof(vc)' {",
      "  if abs(el(vc, idx_m_inc2, `j')) > max_om_v scalar max_om_v = abs(el(vc, idx_m_inc2, `j'))",
      "  if abs(el(vc, idx_h_zc, `j')) > max_om_v scalar max_om_v = abs(el(vc, idx_h_zc, `j'))",
      "}",
      'display "COL_MAX_V=" %16.10g max_om_v',
      "capture confirm matrix e(Cns)",
      'display "COL_RC_CNS=" _rc',
      # User constraint protects a collinear column from omission
      "constraint define 10 [gpa]inc2 = 0.01",
      "eregress gpa income inc2, constraints(10)",
      'display "COL_PROT_INC2=" %16.10g abs(_b[gpa:inc2] - 0.01)',
      'display "COL_PROT_INC=" %16.10g abs(_b[gpa:income])',
      # 2. dydx(*) includes excluded continuous & factor instruments with 0 effect / 0 SE
      "generate double z_excl = income * income / 100",
      "eregress gpa income, endogenous(hsgpa = income z_excl i.hscomp)",
      "margins, dydx(*)",
      'display "DX_EX_COLS=" %12.0f colsof(r(b))',
      'display "DX_EX_B1=" %16.10g abs(el(r(b), 1, 1))',
      'display "DX_EX_B2_DIFF=" %16.10g abs(el(r(b), 1, 2) - _b[gpa:hsgpa])',
      'display "DX_EX_B3=" %16.10g abs(el(r(b), 1, 3))',
      'display "DX_EX_B4=" %16.10g abs(el(r(b), 1, 4))',
      'display "DX_EX_B5=" %16.10g abs(el(r(b), 1, 5))',
      'display "DX_EX_V3=" %16.10g abs(el(r(V), 3, 3))',
      'display "DX_EX_V4=" %16.10g abs(el(r(V), 4, 4))',
      'display "DX_EX_V5=" %16.10g abs(el(r(V), 5, 5))',
      # 3. Linear constraints on cut2+ (direct cutpoints) + .ster round-trip + cross-regime + r(412)
      "generate byte gpa_cat = cond(gpa < 2.5, 1, cond(gpa < 3.2, 2, 3))",
      "constraint define 1 [/gpa_cat]cut2 = 1.5",
      "eoprobit gpa_cat income hsgpa, constraints(1)",
      'display "C2_FIX_DIFF=" %16.10g abs(_b[/gpa_cat:cut2] - 1.5)',
      'display "C2_FIX_ORD=" %12.0f (_b[/gpa_cat:cut1] < _b[/gpa_cat:cut2])',
      "constraint define 2 [/gpa_cat]cut2 - [/gpa_cat]cut1 = 1.0",
      "eoprobit gpa_cat income hsgpa, constraints(2)",
      'display "C2_GAP_DIFF=" %16.10g abs((_b[/gpa_cat:cut2] - _b[/gpa_cat:cut1]) - 1.0)',
      "predict double eo_c2_pre, mean",
      sprintf('estimates save "%s", replace', eo_c2_ster),
      "ereturn clear",
      sprintf('estimates use "%s"', eo_c2_ster),
      "predict double eo_c2_post, mean",
      "generate double d_eo_c2 = abs(eo_c2_post - eo_c2_pre)",
      "summarize d_eo_c2",
      'display "C2_STER_DIFF=" %16.10g r(max)',
      "constraint define 3 [/gpa_cat]0.program#c.cut2 = [/gpa_cat]1.program#c.cut2",
      "eoprobit gpa_cat income hsgpa, entreat(program = income i.roommate) constraints(3)",
      'display "C2_XREG_DIFF=" %16.10g abs(_b[/gpa_cat:0.program#c.cut2] - _b[/gpa_cat:1.program#c.cut2])',
      'display "C2_XREG_ORD=" %12.0f (_b[/gpa_cat:0.program#c.cut1] < _b[/gpa_cat:0.program#c.cut2] & _b[/gpa_cat:1.program#c.cut1] < _b[/gpa_cat:1.program#c.cut2])',
      "constraint define 4 [/gpa_cat]cut1 = 2",
      "constraint define 5 [/gpa_cat]cut2 = 1",
      "capture eoprobit gpa_cat income hsgpa, constraints(4 5)",
      'display "RC_BAD_CUT=" _rc',
      # 4. margins, noesample vce(unconditional) must raise r(198)
      "eoprobit gpa_cat income hsgpa, vce(robust)",
      "capture margins, noesample vce(unconditional)",
      'display "RC_NOES_UNC=" _rc'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "omitted because of collinearity")
  expect_manual_output_match(res, "\\(omitted\\)")
  expect_manual_num_approx(res, "COL_DLL", 0, tol = 1e-6)
  expect_equal(manual_num(res, "COL_DFM"), 2)
  expect_manual_num_approx(res, "COL_DCHI2", 0, tol = 1e-5)
  expect_manual_num_approx(res, "COL_DB_INC", 0, tol = 1e-6)
  expect_manual_num_approx(res, "COL_DSE_INC", 0, tol = 1e-6)
  expect_manual_num_approx(res, "COL_DB_HS", 0, tol = 1e-6)
  expect_manual_num_approx(res, "COL_B_INC2", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_SE_INC2", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_B_ZC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_SE_ZC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_HB_INC2", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_HSE_INC2", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_HB_ZC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_HSE_ZC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "COL_MAX_V", 0, tol = 1e-12)
  expect_true(manual_num(res, "COL_RC_CNS") != 0)
  expect_manual_num_approx(res, "COL_PROT_INC2", 0, tol = 1e-10)
  expect_manual_num_approx(res, "COL_PROT_INC", 0, tol = 1e-12)
  expect_equal(manual_num(res, "DX_EX_COLS"), 5)
  expect_true(manual_num(res, "DX_EX_B1") > 0)
  expect_manual_num_approx(res, "DX_EX_B2_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DX_EX_B3", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DX_EX_B4", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DX_EX_B5", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DX_EX_V3", 0, tol = 1e-12)
  expect_manual_num_approx(res, "DX_EX_V4", 0, tol = 1e-12)
  expect_manual_num_approx(res, "DX_EX_V5", 0, tol = 1e-12)
  expect_manual_num_approx(res, "C2_FIX_DIFF", 0, tol = 1e-10)
  expect_equal(manual_num(res, "C2_FIX_ORD"), 1)
  expect_manual_num_approx(res, "C2_GAP_DIFF", 0, tol = 1e-10)
  expect_manual_num_approx(res, "C2_STER_DIFF", 0, tol = 1e-10)
  expect_manual_num_approx(res, "C2_XREG_DIFF", 0, tol = 1e-10)
  expect_equal(manual_num(res, "C2_XREG_ORD"), 1)
  expect_equal(manual_num(res, "RC_BAD_CUT"), 412)
  expect_equal(manual_num(res, "RC_NOES_UNC"), 198)
})
