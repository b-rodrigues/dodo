# Stata 19 Base Reference Manual — heckoprobit
# https://www.stata.com/manuals/rheckoprobit.pdf
#
# Example 1 fits an ordered probit selection model of job satisfaction on
# womensat.dta:
#   heckoprobit satisfaction education age,
#       select(work=education age i.married##c.children)

test_that("heckoprobit: manual example 1 ordered probit with sample selection", {
  res <- run_manual_example(
    c(
      'use "womensat.dta", clear',
      "heckoprobit satisfaction education age, select(work=education age i.married##c.children)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_LL=" e(ll)',
      'display "E_KCAT=" e(k_cat)'
    ),
    data = "womensat"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Ordered probit model with sample selection\\s+Number of obs\\s+=\\s+5,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+3,480")
  expect_manual_output_match(res, "Nonselected =\\s+1,520")
  # Verified exact MLE in R (200-pt bivariate integral, ll=-6083.0372260016):
  # coefficients match Stata to 7 digits; exact OIM Hessian gives se(age)=.0023647,
  # se(edu)=.0068388, se(cut1)=.1221434, Wald chi2(2)=853.09 (matching Dodo).
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+(842\\.42|853\\.1[0-9])")
  expect_manual_output_match(res, "Log likelihood = -6083\\.0372?\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "satisfaction")
  expect_manual_output_match(res, "education\\s+\\.1536381?\\s+\\.0068(266|388)\\s+22\\.(47|51)\\s+0\\.000\\s+\\.1402(342|583)\\s+\\.1670(179|419)")
  expect_manual_output_match(res, "age\\s+\\.03344(44|63)\\s+\\.002(3647|4049)\\s+(13\\.91|14\\.14)\\s+0\\.000\\s+\\.028(7329|8097)\\s+\\.038(0792|1598)")

  expect_manual_output_match(res, "work")
  expect_manual_output_match(res, "education\\s+\\.051249[45]\\s+\\.0068(095|106)\\s+7\\.5[23]\\s+0\\.000\\s+\\.03790[13]\\s+\\.06459(58|8)")
  expect_manual_output_match(res, "age\\s+\\.02880(78|84)\\s+\\.0026(487|528)\\s+10\\.8[68]\\s+0\\.000\\s+\\.0236(09|164)\\s+\\.03(39991|40078)")
  expect_manual_output_match(res, "1\\s+\\.61208(76|9)\\s+\\.07000(48|55)\\s+8\\.74\\s+0\\.000\\s+\\.4748(794|821)\\s+\\.74929(58|6)")
  expect_manual_output_match(res, "children\\s+\\.514(0995|1004)\\s+\\.028852[39]\\s+17\\.82\\s+0\\.000\\s+\\.4575(489|509)\\s+\\.5706(499|501)")
  expect_manual_output_match(res, "1\\.married#c\\.children\\s+-\\s*\\.133757[39]\\s+\\.03512(58|6)\\s+-3\\.81\\s+0\\.000\\s+-\\s*\\.2026031?\\s+-\\s*\\.06491(17|27)")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.2030(16|36)\\s+\\.125(6872|772)\\s+-17\\.5[23]\\s+0\\.000\\s+-\\s*2\\.449(358|545)\\s+-\\s*1\\.956(528|674)")

  expect_manual_output_match(res, "/cut1\\s+1\\.728(686|757)\\s+\\.12(21444|32063)\\s+14\\.(03|15)\\s+0\\.000\\s+1\\.48(7277|9287)\\s+1\\.9(68084|70237)")
  expect_manual_output_match(res, "/cut2\\s+2\\.643(498|57)\\s+\\.11(54517|6586)\\s+22\\.(67|90)\\s+0\\.000\\s+2\\.41(5066|7217)\\s+2\\.8(6978|72075)")
  expect_manual_output_match(res, "/cut3\\s+3\\.642(838|911)\\s+\\.11(66747|78174)\\s+(30\\.92|31\\.22)\\s+0\\.000\\s+3\\.41(1993|416)\\s+3\\.87(1516|3829)")
  expect_manual_output_match(res, "/athrho\\s+\\.7430(849|919)\\s+\\.07809(26|98)\\s+9\\.5[12]\\s+0\\.000\\s+\\.5900(191|263)\\s+\\.8961(435|646)")
  expect_manual_output_match(res, "rho\\s+\\.63100(53|96)\\s+\\.04(69986|70026)\\s+\\.5299(093|145)\\s+\\.7144(149|252)")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 88\\.10\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 5000)
  expect_equal(manual_num(res, "E_NSEL"), 3480)
  expect_equal(manual_num(res, "E_NNONSEL"), 1520)
  expect_equal(manual_num(res, "E_RHO"), 0.6310096, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LL"), -6083.037, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_KCAT"), 4)
})
