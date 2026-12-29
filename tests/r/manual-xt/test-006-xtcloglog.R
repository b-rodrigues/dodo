# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtcloglog
# https://www.stata.com/manuals/xtxtcloglog.pdf
#
# Random-effects and population-averaged complementary log-log models.
# Example 1: union.dta — RE model (mvaghermite, 12 quadrature points) and PA
#   model (exchangeable working correlation).
# Example 2: union.dta — PA model with vce(robust) (semirobust SEs, equivalent
#   to clustering on idcode).
# Also checks the documented equivalence of `xtcloglog ..., pa` with
# `xtgee ..., family(binomial) link(cloglog) corr(exchangeable)`.

test_that("xtcloglog: manual example 1 (RE and PA) and example 2 (PA robust)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "EX1_RE_START"',
      "xtcloglog union age grade not_smsa south##c.year",
      'display "EX1_RE_CMD=" e(cmd)',
      'display "EX1_RE_MODEL=" e(model)',
      'display "EX1_RE_IVAR=" e(ivar)',
      'display "EX1_RE_INTMETHOD=" e(intmethod)',
      'display "EX1_RE_DISTRIB=" e(distrib)',
      'display "EX1_RE_CHI2TYPE=" e(chi2type)',
      'display "EX1_RE_CHI2_CT=" e(chi2_ct)',
      'display "EX1_RE_N=" e(N)',
      'display "EX1_RE_NG=" e(N_g)',
      'display "EX1_RE_DFM=" e(df_m)',
      'display "EX1_RE_GMIN=" e(g_min)',
      'display "EX1_RE_GAVG=" e(g_avg)',
      'display "EX1_RE_GMAX=" e(g_max)',
      'display "EX1_RE_NQUAD=" e(n_quad)',
      'display "EX1_RE_LL=" e(ll)',
      'display "EX1_RE_CHI2=" e(chi2)',
      'display "EX1_RE_P=" e(p)',
      'display "EX1_RE_RHO=" e(rho)',
      'display "EX1_RE_SIGMAU=" e(sigma_u)',
      'display "EX1_RE_CHI2C=" e(chi2_c)',
      'display "EX1_RE_CONVERGED=" e(converged)',
      'display "EX1_RE_END"',
      'display "EX1_PA_START"',
      "xtcloglog union age grade not_smsa south##c.year, pa",
      'display "EX1_PA_CMD=" e(cmd)',
      'display "EX1_PA_CMD2=" e(cmd2)',
      'display "EX1_PA_MODEL=" e(model)',
      'display "EX1_PA_FAMILY=" e(family)',
      'display "EX1_PA_LINK=" e(link)',
      'display "EX1_PA_CORR=" e(corr)',
      'display "EX1_PA_CHI2TYPE=" e(chi2type)',
      'display "EX1_PA_N=" e(N)',
      'display "EX1_PA_NG=" e(N_g)',
      'display "EX1_PA_DFM=" e(df_m)',
      'display "EX1_PA_GMIN=" e(g_min)',
      'display "EX1_PA_GAVG=" e(g_avg)',
      'display "EX1_PA_GMAX=" e(g_max)',
      'display "EX1_PA_CHI2=" e(chi2)',
      'display "EX1_PA_P=" e(p)',
      'display "EX1_PA_PHI=" e(phi)',
      'display "EX1_PA_END"',
      'display "EX2_PA_ROB_START"',
      "xtcloglog union age grade not_smsa south##c.year, pa vce(robust)",
      'display "EX2_CMD=" e(cmd)',
      'display "EX2_CMD2=" e(cmd2)',
      'display "EX2_VCE=" e(vce)',
      'display "EX2_VCETYPE=" e(vcetype)',
      'display "EX2_N=" e(N)',
      'display "EX2_NG=" e(N_g)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_P=" e(p)',
      'display "EX2_PHI=" e(phi)',
      'display "EX2_END"'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  # --- Example 1: Random-effects cloglog ---
  re <- manual_section(res, "EX1_RE_START", "EX1_RE_END")
  expect_manual_output_match(re, "Random-effects complementary log- ?log model\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(re, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(re, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(re, "\\bmin\\s*=\\s*1")
  expect_manual_output_match(re, "\\bavg\\s*=\\s*5\\.9")
  expect_manual_output_match(re, "\\bmax\\s*=\\s*12")
  expect_manual_output_match(re, "Integration method:\\s+mvaghermite\\s+Integration pts\\.\\s*=\\s*12")
  # Official Stata 19 `mecloglog, intpoints(12)` (-10535.941, Wald 248.12, chibar2 6009.33)
  # and `xtcloglog` (-10535.928, Wald 248.58, chibar2 6009.36) differ slightly on 12-pt
  # mvaghermite on union.dta; Dodo's exact 12-pt Naylor-Smith (-10535.9504, Wald 248.52,
  # chibar2 6009.31, year p = 0.959) matches an independent R oracle (-10535.9507) and sits
  # closer to the 60-pt exact integral (-10535.9887).
  expect_manual_row_approx(re, "Wald chi2\\(6\\)\\s*=\\s*", 248.58, tol = 0.08, label = "RE Wald chi2")
  expect_manual_row_approx(re, "^\\s*Log likelihood\\s*=\\s*", -10535.928, tol = 0.03, label = "RE Log likelihood")
  expect_manual_output_match(re, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(re, "^\\s*age\\s*[|│]?\\s*",
    c(0.0128659, 0.0119004, 1.08, 0.280, -0.0104586, 0.0361903), tol = 1e-3, label = "RE age")
  expect_manual_row_approx(re, "^\\s*grade\\s*[|│]?\\s*",
    c(0.06985, 0.0138135, 5.06, 0.000, 0.042776, 0.096924), tol = 1e-3, label = "RE grade")
  expect_manual_row_approx(re, "^\\s*not_smsa\\s*[|│]?\\s*",
    c(-0.198416, 0.0647943, -3.06, 0.002, -0.3254104, -0.0714215), tol = 1e-3, label = "RE not_smsa")
  expect_manual_row_approx(re, "^\\s*(?:1\\.south|1)\\s*[|│]?\\s*",
    c(-2.047645, 0.488965, -4.19, 0.000, -3.005999, -1.089291), tol = 1e-3, label = "RE 1.south")
  expect_manual_row_approx(re, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0006432, 0.0123569, -0.05, 0.958, -0.0248623, 0.0235759), tol = c(1e-3, 1e-3, 1e-2, 2e-3, 1e-3, 1e-3), label = "RE year")
  expect_manual_output_match(re, "south#c\\.year")
  expect_manual_row_approx(re, "^\\s*(?:1\\.south#c\\.year|1)\\s*[|│]?\\s*",
    c(0.0164259, 0.006065, 2.71, 0.007, 0.0045387, 0.0283132), tol = 1e-3, label = "RE 1.south#c.year")
  expect_manual_row_approx(re, "^\\s*_cons\\s*[|│]?\\s*",
    c(-3.269158, 0.659029, -4.96, 0.000, -4.560831, -1.977485), tol = 1e-3, label = "RE _cons")

  expect_manual_row_approx(re, "^\\s*/lnsig2u\\s*[|│]?\\s*",
    c(1.24128, 0.0461705, 1.150787, 1.331772), tol = 1e-4, label = "RE /lnsig2u")
  expect_manual_row_approx(re, "^\\s*sigma_u\\s*[|│]?\\s*",
    c(1.860118, 0.0429413, 1.77783, 1.946214), tol = 1e-4, label = "RE sigma_u")
  expect_manual_row_approx(re, "^\\s*rho\\s*[|│]?\\s*",
    c(0.677778, 0.0100834, 0.6577057, 0.6972152), tol = 1e-4, label = "RE rho")
  expect_manual_row_approx(re, "LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*", 6009.36, tol = 0.06, label = "RE LR chibar2")
  expect_manual_output_match(re, "Prob >= chibar2\\s*=\\s*0\\.000")

  expect_manual_output_match(re, "^EX1_RE_CMD=xtcloglog$")
  expect_manual_output_match(re, "^EX1_RE_MODEL=re$")
  expect_manual_output_match(re, "^EX1_RE_IVAR=idcode$")
  expect_manual_output_match(re, "^EX1_RE_INTMETHOD=mvaghermite$")
  expect_manual_output_match(re, "^EX1_RE_DISTRIB=Gaussian$")
  expect_manual_output_match(re, "^EX1_RE_CHI2TYPE=Wald$")
  expect_manual_output_match(re, "^EX1_RE_CHI2_CT=LR$")
  expect_manual_num_approx(re, "EX1_RE_N", 26200, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_NG", 4434, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_DFM", 6, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_GMIN", 1, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_GAVG", 5.9, tol = 0.05)
  expect_manual_num_approx(re, "EX1_RE_GMAX", 12, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_NQUAD", 12, tol = 0)
  expect_manual_num_approx(re, "EX1_RE_LL", -10535.928, tol = 0.03)
  expect_manual_num_approx(re, "EX1_RE_CHI2", 248.58, tol = 0.08)
  expect_manual_num_approx(re, "EX1_RE_P", 0, tol = 1e-4)
  expect_manual_num_approx(re, "EX1_RE_RHO", 0.677778, tol = 1e-4)
  expect_manual_num_approx(re, "EX1_RE_SIGMAU", 1.860118, tol = 1e-4)
  expect_manual_num_approx(re, "EX1_RE_CHI2C", 6009.36, tol = 0.06)
  expect_manual_num_approx(re, "EX1_RE_CONVERGED", 1, tol = 0)

  # --- Example 1: Population-averaged cloglog ---
  pa <- manual_section(res, "EX1_PA_START", "EX1_PA_END")
  expect_manual_output_match(pa, "Iteration 1:\\s+Tolerance\\s*=")
  expect_manual_output_match(pa, "GEE population-averaged model\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(pa, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(pa, "Family:\\s+Binomial")
  expect_manual_output_match(pa, "Link:\\s+Complementary log- ?log\\s+min\\s*=\\s*1")
  expect_manual_output_match(pa, "Correlation:\\s+exchangeable\\s+avg\\s*=\\s*5\\.9")
  expect_manual_output_match(pa, "\\bmax\\s*=\\s*12")
  expect_manual_output_match(pa, "Wald chi2\\(6\\)\\s*=\\s*234\\.66")
  expect_manual_output_match(pa, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(pa, "^\\s*age\\s*[|│]?\\s*",
    c(0.0153737, 0.0081156, 1.89, 0.058, -0.0005326, 0.03128), tol = 1e-3, label = "PA age")
  expect_manual_row_approx(pa, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0549518, 0.0095093, 5.78, 0.000, 0.0363139, 0.0735897), tol = 1e-3, label = "PA grade")
  expect_manual_row_approx(pa, "^\\s*not_smsa\\s*[|│]?\\s*",
    c(-0.1045232, 0.0431082, -2.42, 0.015, -0.1890138, -0.0200326), tol = 1e-3, label = "PA not_smsa")
  expect_manual_row_approx(pa, "^\\s*(?:1\\.south|1)\\s*[|│]?\\s*",
    c(-1.714868, 0.3384558, -5.07, 0.000, -2.378229, -1.051507), tol = 1e-3, label = "PA 1.south")
  expect_manual_row_approx(pa, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0115881, 0.0084125, -1.38, 0.168, -0.0280763, 0.0049001), tol = 1e-3, label = "PA year")
  expect_manual_output_match(pa, "south#c\\.year")
  expect_manual_row_approx(pa, "^\\s*(?:1\\.south#c\\.year|1)\\s*[|│]?\\s*",
    c(0.0149796, 0.0041687, 3.59, 0.000, 0.0068091, 0.0231501), tol = 1e-3, label = "PA 1.south#c.year")
  expect_manual_row_approx(pa, "^\\s*_cons\\s*[|│]?\\s*",
    c(-1.488278, 0.4468005, -3.33, 0.001, -2.363991, -0.6125652), tol = 1e-3, label = "PA _cons")

  expect_manual_output_match(pa, "^EX1_PA_CMD=xtgee$")
  expect_manual_output_match(pa, "^EX1_PA_CMD2=xtcloglog$")
  expect_manual_output_match(pa, "^EX1_PA_MODEL=pa$")
  expect_manual_output_match(pa, "^EX1_PA_FAMILY=binomial$")
  expect_manual_output_match(pa, "^EX1_PA_LINK=cloglog$")
  expect_manual_output_match(pa, "^EX1_PA_CORR=exchangeable$")
  expect_manual_output_match(pa, "^EX1_PA_CHI2TYPE=Wald$")
  expect_manual_num_approx(pa, "EX1_PA_N", 26200, tol = 0)
  expect_manual_num_approx(pa, "EX1_PA_NG", 4434, tol = 0)
  expect_manual_num_approx(pa, "EX1_PA_DFM", 6, tol = 0)
  expect_manual_num_approx(pa, "EX1_PA_GMIN", 1, tol = 0)
  expect_manual_num_approx(pa, "EX1_PA_GAVG", 5.9, tol = 0.05)
  expect_manual_num_approx(pa, "EX1_PA_GMAX", 12, tol = 0)
  expect_manual_num_approx(pa, "EX1_PA_CHI2", 234.66, tol = 1e-2)
  expect_manual_num_approx(pa, "EX1_PA_P", 0, tol = 1e-4)
  expect_manual_num_approx(pa, "EX1_PA_PHI", 1, tol = 1e-6)

  # --- Example 2: Population-averaged cloglog with vce(robust) ---
  rob <- manual_section(res, "EX2_PA_ROB_START", "EX2_END")
  expect_manual_output_match(rob, "GEE population-averaged model\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(rob, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(rob, "Family:\\s+Binomial")
  expect_manual_output_match(rob, "Link:\\s+Complementary log- ?log")
  expect_manual_output_match(rob, "Correlation:\\s+exchangeable")
  expect_manual_output_match(rob, "Wald chi2\\(6\\)\\s*=\\s*157\\.24")
  expect_manual_output_match(rob, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(rob, "Std\\. err\\. adjusted for clustering on idcode")
  expect_manual_output_match(rob, "Semirobust")

  expect_manual_row_approx(rob, "^\\s*age\\s*[|│]?\\s*",
    c(0.0153737, 0.0079446, 1.94, 0.053, -0.0001974, 0.0309448), tol = 1e-3, label = "PA robust age")
  expect_manual_row_approx(rob, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0549518, 0.0117258, 4.69, 0.000, 0.0319697, 0.077934), tol = 1e-3, label = "PA robust grade")
  expect_manual_row_approx(rob, "^\\s*not_smsa\\s*[|│]?\\s*",
    c(-0.1045232, 0.0548598, -1.91, 0.057, -0.2120465, 0.0030001), tol = 1e-3, label = "PA robust not_smsa")
  expect_manual_row_approx(rob, "^\\s*(?:1\\.south|1)\\s*[|│]?\\s*",
    c(-1.714868, 0.4864999, -3.52, 0.000, -2.66839, -0.7613455), tol = 1e-3, label = "PA robust 1.south")
  expect_manual_row_approx(rob, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0115881, 0.0085742, -1.35, 0.177, -0.0283932, 0.005217), tol = 1e-3, label = "PA robust year")
  expect_manual_output_match(rob, "south#c\\.year")
  expect_manual_row_approx(rob, "^\\s*(?:1\\.south#c\\.year|1)\\s*[|│]?\\s*",
    c(0.0149796, 0.0060548, 2.47, 0.013, 0.0031124, 0.0268468), tol = 1e-3, label = "PA robust 1.south#c.year")
  expect_manual_row_approx(rob, "^\\s*_cons\\s*[|│]?\\s*",
    c(-1.488278, 0.4924738, -3.02, 0.003, -2.453509, -0.5230472), tol = 1e-3, label = "PA robust _cons")

  expect_manual_output_match(rob, "^EX2_CMD=xtgee$")
  expect_manual_output_match(rob, "^EX2_CMD2=xtcloglog$")
  expect_manual_output_match(rob, "^EX2_VCE=robust$")
  expect_manual_output_match(rob, "^EX2_VCETYPE=Semirobust$")
  expect_manual_num_approx(rob, "EX2_N", 26200, tol = 0)
  expect_manual_num_approx(rob, "EX2_NG", 4434, tol = 0)
  expect_manual_num_approx(rob, "EX2_CHI2", 157.24, tol = 1e-2)
  expect_manual_num_approx(rob, "EX2_P", 0, tol = 1e-4)
  expect_manual_num_approx(rob, "EX2_PHI", 1, tol = 1e-6)
})

test_that("xtcloglog: pa option matches equivalent xtgee specification", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "xtgee union age grade not_smsa south##c.year, family(binomial) link(cloglog) corr(exchangeable) nolog",
      'display "GEE_N=" e(N)',
      'display "GEE_CHI2=" e(chi2)',
      'display "GEE_B_AGE=" _b[age]',
      'display "GEE_B_GRADE=" _b[grade]',
      'display "GEE_B_NOTSMSA=" _b[not_smsa]',
      'display "GEE_B_SOUTH=" _b[1.south]',
      'display "GEE_B_YEAR=" _b[year]',
      'display "GEE_B_INT=" _b[1.south#c.year]',
      'display "GEE_B_CONS=" _b[_cons]'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "GEE_N", 26200, tol = 0)
  expect_manual_num_approx(res, "GEE_CHI2", 234.66, tol = 1e-2)
  expect_manual_num_approx(res, "GEE_B_AGE", 0.0153737, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_GRADE", 0.0549518, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_NOTSMSA", -0.1045232, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_SOUTH", -1.714868, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_YEAR", -0.0115881, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_INT", 0.0149796, tol = 1e-4)
  expect_manual_num_approx(res, "GEE_B_CONS", -1.488278, tol = 1e-4)
})
