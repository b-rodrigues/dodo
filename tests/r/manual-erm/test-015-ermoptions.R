# Stata 19 Extended Regression Models Reference Manual — ERM options
# https://www.stata.com/manuals/ermermoptions.pdf

test_that("ERM manual 015 ermoptions: endogenous, entreat, tobitselect, vce, constraints, quadrature", {
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      'display "OPG_BEGIN"',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) vce(opg) level(90) triintpoints(12) intpoints(64)",
      'display "VCE_OPG=" e(vce)',
      'display "NOMAIN_BEGIN"',
      "eregress gpa hsgpa income, endogenous(hsgpa = income i.hscomp, nomain noconstant)",
      'display "CNS_BEGIN"',
      "constraint define 1 [gpa]income = 0.05",
      "eregress gpa income, endogenous(hsgpa = income i.hscomp) constraints(1)",
      'display "B_INC=" %16.10g _b[gpa:income]',
      'display "CNS_CHI2=" %16.10g e(chi2)',
      'display "CNS_DFM=" %12.0f e(df_m)',
      'display "OFF_BEGIN"',
      "generate double offv = 0.1",
      "eregress gpa income, offset(offv) noconstant",
      'display "OFF_MAC=" e(offset1)',
      'display "TOBITSEL_BEGIN"',
      "generate double sel_t = cond(graduate == 1, gpa, 0)",
      "eregress gpa income, tobitselect(sel_t = income i.roommate i.program, ll(0))",
      'display "TSEL_LL=" e(tsel_ll)',
      'display "TSEL_NSEL=" %12.0f e(N_selected)',
      'display "TSEL_NNON=" %12.0f e(N_nonselected)'
    ),
    data = "class10"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "VCE_OPG"), "opg")
  expect_manual_output_match(res, "90% conf\\. interval")
  expect_manual_num_approx(res, "B_INC", 0.05, tol = 1e-6)
  expect_true(manual_num(res, "CNS_CHI2") > 0)
  expect_equal(manual_num(res, "CNS_DFM"), 1)
  expect_equal(manual_tag(res, "OFF_MAC"), "offv")
  expect_equal(manual_tag(res, "TSEL_LL"), "0")
  expect_equal(manual_num(res, "TSEL_NSEL"), 1528)
  expect_equal(manual_num(res, "TSEL_NNON"), 972)
})

test_that("ERM manual 015 ermoptions: oprobit endogenous, cluster vce, and ghermite work", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi, endogenous(exintensity = bmi i.gym, oprobit pocorrelation)",
      'display "E_CMD1=" e(cmd)',
      'use "class10re.dta", clear',
      "xtset collegeid",
      "xteregress gpa income, endogenous(hsgpa = income i.hscomp, nore) reintmethod(ghermite) reintpoints(9)",
      'display "RE_METHOD=" e(reintmethod)',
      'display "RE_PTS=" %12.0f e(n_requad)'
    ),
    data = c("heartsm", "class10re")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "E_CMD1"), "eprobit")
  expect_equal(manual_tag(res, "RE_METHOD"), "ghermite")
  expect_equal(manual_num(res, "RE_PTS"), 9)
})
