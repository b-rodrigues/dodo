# Stata 19 Multilevel Mixed-Effects Reference Manual — me
# https://www.stata.com/manuals/meme.pdf
#
# Worked examples:
# - Example 1: Growth-curve model (pig.dta)
# - Example 2: Split-plot design (clippings.dta)
# - Example 3: Binomial counts (admissions.dta)
# - Example 4: Growth-curve model with correlated random effects (pig.dta)
# - Example 5: Blocked-diagonal covariance structures (bangladesh.dta)
# - Example 6: Meta analysis (diuretics.dta)
# - Example 7: Three-level ordinal response model (tvsfpors.dta)
# - Example 8: Crossed random effects (pig.dta)
# - Nonlinear models: orange.dta (models NL-a through NL-f)

test_that("ME manual 001 me: Example 1 pig.dta growth curve matches manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "FIT_BEGIN"',
      'mixed weight week || id:',
      'predict r_int, reffects',
      'egen byte tag = tag(id)',
      'display "LIST_BEGIN"',
      'list id r_int if id<=10 & tag'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "LIST_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects ML regression\\s+Number of obs\\s*=\\s*432")
  expect_manual_row_approx(fit, "Wald chi2\\(1\\)\\s*=", 25337.49, tol = 10.0, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -1014.9268, tol = 1e-3, label = "ll")
  expect_manual_row_approx(fit, "^\\s*week\\s+", c(6.209896, 0.0390124, 159.18, 0.000), tol = 1e-3, label = "week")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(19.35561, 0.5974059, 32.40, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(14.81751, 3.124225), tol = 2e-2, label = "var(_cons)")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(4.383264, 0.3163348), tol = 5e-3, label = "var(Residual)")
  expect_manual_row_approx(fit, "chibar2\\(01\\)\\s*=", 472.65, tol = 0.5, label = "chibar2")

  lst <- manual_section(res, "LIST_BEGIN")
  expect_manual_row_approx(lst, "\\s+1\\s+", -1.683105, tol = 2e-3, label = "id 1")
  expect_manual_row_approx(lst, "\\s+2\\s+", 0.8987018, tol = 2e-3, label = "id 2")
  expect_manual_row_approx(lst, "\\s+9\\s+", -6.739143, tol = 5e-3, label = "id 9")
  expect_manual_row_approx(lst, "\\s+10\\s+", 1.16764, tol = 2e-3, label = "id 10")
})

test_that("ME manual 001 me: Example 2 clippings.dta split-plot matches manual", {
  res <- run_manual_example(
    c(
      'use "clippings.dta", clear',
      'egen wpunit = group(nitrogen block)',
      'display "FIT_BEGIN"',
      'mixed chlorophyll ibn.nitrogen##ibn.thatch ibn.block, noomitted noconstant || wpunit:, reml',
      'display "M1_BEGIN"',
      'margins thatch#nitrogen',
      'marginsplot, ytitle(Chlorophyll (mg/g))',
      'graph export "ex2_margins.svg", replace',
      'display "M2_BEGIN"',
      'margins thatch',
      'display "M3_BEGIN"',
      'margins nitrogen'
    ),
    data = "clippings"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "M1_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects REML regression\\s+Number of obs\\s*=\\s*24")
  expect_manual_row_approx(fit, "Number of groups\\s*=", 8, tol = 0, label = "groups")
  expect_manual_row_approx(fit, "Wald chi2\\(13\\)\\s*=", 2438.36, tol = 2.0, label = "Wald")
  expect_manual_row_approx(fit, "Log restricted-likelihood\\s*=", -13.203125, tol = 1e-2, label = "reml ll")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(0.0682407, 0.1195933), tol = 3e-3, label = "var(_cons)")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(0.2145833, 0.1072917), tol = 3e-3, label = "var(Residual)")
  expect_manual_row_approx(fit, "chibar2\\(01\\)\\s*=", 0.53, tol = 0.05, label = "chibar2")

  m2 <- manual_section(res, "M2_BEGIN", "M3_BEGIN")
  expect_manual_row_approx(m2, "^\\s*2\\s+", c(5.825, 0.188024), tol = 5e-3, label = "thatch 2")
  expect_manual_row_approx(m2, "^\\s*5\\s+", c(6.45, 0.188024), tol = 5e-3, label = "thatch 5")
  expect_manual_row_approx(m2, "^\\s*8\\s+", c(6.7875, 0.188024), tol = 5e-3, label = "thatch 8")

  m3 <- manual_section(res, "M3_BEGIN")
  expect_manual_row_approx(m3, "Urea\\s+", c(4.766667, 0.2643563), tol = 5e-3, occurrence = 1L, label = "Urea")
  expect_manual_row_approx(m3, "IBDU\\s+", c(6.766667, 0.2643563), tol = 5e-3, label = "IBDU")
  expect_manual_row_approx(m3, "Urea \\(SC\\)\\s+", c(8.133333, 0.2643563), tol = 5e-3, label = "Urea SC")

  expect_manual_plot_saved(res, "ex2_margins.svg")
})

test_that("ME manual 001 me: Example 3 admissions.dta binomial melogit matches manual", {
  res <- run_manual_example(
    c(
      'use "admissions.dta", clear',
      'melogit nadmitted female || department:, binomial(napplied) or',
      'predict anscres, anscombe',
      'twoway (scatter anscres department if female, msymbol(S)) (scatter anscres department if !female, msymbol(T)), yline(-2 2)',
      'graph export "ex3_ansc.svg", replace'
    ),
    data = "admissions"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*46")
  expect_manual_row_approx(res, "Number of groups\\s*=", 23, tol = 0, label = "groups")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 2.14, tol = 0.05, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -140.61628, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*female\\s+", c(1.176898, 0.1310535, 1.46, 0.144), tol = 5e-3, label = "female OR")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.7907009, 0.2057191, -0.90, 0.367), tol = 5e-3, label = "_cons OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(1.345383, 0.460702), tol = 1e-2, label = "var(_cons)")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 318.77, tol = 1.0, label = "chibar2")
  expect_manual_plot_saved(res, "ex3_ansc.svg")
})

test_that("ME manual 001 me: Examples 4 and 8 pig.dta correlated slopes and crossed effects match manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "EX4_BEGIN"',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "EX8_BEGIN"',
      'mixed weight week || _all: R.id || _all: R.week',
      'display "EX8B_BEGIN"',
      'mixed weight week || _all: R.week || id:'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN", "EX8_BEGIN")
  expect_manual_row_approx(ex4, "Log likelihood\\s*=", -868.96185, tol = 1e-3, label = "ex4 ll")
  expect_manual_row_approx(ex4, "var\\(week\\)", c(0.3715251, 0.0812958), tol = 2e-3, label = "ex4 var week")
  expect_manual_row_approx(ex4, "var\\(_cons\\)", c(6.823363, 1.566194), tol = 1e-2, label = "ex4 var cons")
  expect_manual_row_approx(ex4, "cov\\(week,_cons\\)", c(-0.0984378, 0.2545767), tol = 2e-3, label = "ex4 cov")

  ex8 <- manual_section(res, "EX8_BEGIN", "EX8B_BEGIN")
  expect_manual_row_approx(ex8, "Wald chi2\\(1\\)\\s*=", 13258.28, tol = 10.0, label = "ex8 Wald")
  expect_manual_row_approx(ex8, "Log likelihood\\s*=", -1013.824, tol = 1e-2, label = "ex8 ll")
  expect_manual_row_approx(ex8, "var\\(R\\.id\\)", c(14.83623, 3.126142), tol = 2e-2, label = "ex8 var id")
  expect_manual_row_approx(ex8, "var\\(R\\.week\\)", c(0.0849874, 0.0868856), tol = 5e-3, label = "ex8 var week")
  expect_manual_row_approx(ex8, "var\\(Residual\\)", c(4.297328, 0.3134404), tol = 5e-3, label = "ex8 var res")
  expect_manual_row_approx(ex8, "chi2\\(2\\)\\s*=", 474.85, tol = 0.5, label = "ex8 LR chi2")

  ex8b <- manual_section(res, "EX8B_BEGIN")
  expect_manual_row_approx(ex8b, "Log likelihood\\s*=", -1013.824, tol = 1e-2, label = "ex8b ll")
})

test_that("ME manual 001 me: Example 5 bangladesh.dta block-diagonal exchangeable matches manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use i.urban age i.children || district: i.children, cov(exchangeable) || district:, or nolog baselevel nofvlabel'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Wald chi2\\(5\\)\\s*=", 100.01, tol = 0.5, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1206.2397, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(2.105163, 0.2546604, 6.15, 0.000), tol = 5e-3, occurrence = 1L, label = "urban OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.1870273, 0.0787274), tol = 5e-3, label = "var cons")
  expect_manual_row_approx(res, "chi2\\(3\\)\\s*=", 44.57, tol = 0.2, label = "LR chi2")
})

test_that("ME manual 001 me: Example 6 diuretics.dta meta-analysis matches manual", {
  res <- run_manual_example(
    c(
      'use "diuretics.dta", clear',
      'mkmat var, mat(f)',
      'matrix f = diag(f)',
      'display "EX6A_BEGIN"',
      'meglm lnor || _all: ibn.trial, nocons cov(fixed(f)) intm(laplace) nocnsreport',
      'display "EX6B_BEGIN"',
      'constraint 1 _b[/var(std[trial])] = 1',
      'meglm lnor || trial: std, nocons constraints(1)'
    ),
    data = "diuretics"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6a <- manual_section(res, "EX6A_BEGIN", "EX6B_BEGIN")
  expect_manual_row_approx(ex6a, "Log likelihood\\s*=", -9.4552759, tol = 1e-2, label = "ex6a ll")
  expect_manual_row_approx(ex6a, "^\\s*_cons\\s+", c(-0.5166151, 0.2059448, -2.51, 0.012), tol = 5e-3, label = "ex6a _cons")
  expect_manual_row_approx(ex6a, "var\\(e\\.lnor\\)", c(0.2377469, 0.1950926), tol = 5e-3, label = "ex6a var e")

  ex6b <- manual_section(res, "EX6B_BEGIN")
  expect_manual_row_approx(ex6b, "Log likelihood\\s*=", -9.4552759, tol = 1e-2, label = "ex6b ll")
  expect_manual_row_approx(ex6b, "^\\s*_cons\\s+", c(-0.5166151, 0.2059448, -2.51, 0.012), tol = 5e-3, label = "ex6b _cons")
  expect_manual_row_approx(ex6b, "var\\(e\\.lnor\\)", c(0.2377469, 0.1950926), tol = 5e-3, label = "ex6b var e")
})

test_that("ME manual 001 me: Example 7 tvsfpors.dta 3-level meoprobit matches manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meoprobit thk prethk cc##tv || school: || class:'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Wald chi2\\(4\\)\\s*=", 124.20, tol = 0.5, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -2116.6981, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0186456, 0.0160226), tol = 2e-3, occurrence = 1L, label = "school var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0519974, 0.0224014), tol = 2e-3, occurrence = 2L, label = "class var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 22.13, tol = 0.1, label = "LR chi2")
})

test_that("ME manual 001 me: Nonlinear models orange.dta match manual", {
  res <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'display "NLA_BEGIN"',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3}))',
      'display "NLB_BEGIN"',
      'menl circumf = {phi1:}/(1+exp(-(age-{b2})/{b3})), define(phi1: {b1}+{U1[tree]})',
      'display "NLC_BEGIN"',
      'menl circumf = {phi1:}/(1+exp(-(age-{b2})/{b3})), define(phi1: U1[tree], xb)',
      'display "NLE_BEGIN"',
      'menl circumf = {phi1:}/(1+exp(-(age-{phi2:})/{b3})), define(phi1: U1[tree], xb) define(phi2: U2[tree], xb)',
      'display "NLF_BEGIN"',
      'menl circumf = {phi1:}/(1+exp(-(age-{phi2:})/{b3})), define(phi1: U1[tree], xb) define(phi2: U2[tree], xb) covariance(U1 U2, unstructured)'
    ),
    data = "orange"
  )

  expect_identical(res$status, 0L, info = res$output)

  nla <- manual_section(res, "NLA_BEGIN", "NLB_BEGIN")
  expect_manual_row_approx(nla, "log likelihood\\s*=", -131.58458, tol = 0.05, label = "nla ll")
  expect_manual_row_approx(nla, "/b1\\s+", c(191.049, 16.15403), tol = 0.1, label = "nla b1")
  expect_manual_row_approx(nla, "/b2\\s+", c(722.556, 35.15082), tol = 0.5, label = "nla b2")
  expect_manual_row_approx(nla, "/b3\\s+", c(344.1624, 27.14739), tol = 0.5, label = "nla b3")
  expect_manual_row_approx(nla, "var\\(U1\\)", c(991.1514, 639.4637), tol = 2.0, label = "nla var U1")
  expect_manual_row_approx(nla, "var\\(Residual\\)", c(61.56371, 15.89568), tol = 0.2, label = "nla var res")

  nlb <- manual_section(res, "NLB_BEGIN", "NLC_BEGIN")
  expect_manual_row_approx(nlb, "log likelihood\\s*=", -131.58458, tol = 0.05, label = "nlb ll")

  nlc <- manual_section(res, "NLC_BEGIN", "NLE_BEGIN")
  expect_manual_row_approx(nlc, "log likelihood\\s*=", -131.58458, tol = 0.05, label = "nlc ll")

  nle <- manual_section(res, "NLE_BEGIN", "NLF_BEGIN")
  expect_manual_row_approx(nle, "log likelihood\\s*=", -131.58026, tol = 0.05, label = "nle ll")
  expect_manual_row_approx(nle, "var\\(U1\\)", c(1012.15, 666.2808), tol = 5.0, label = "nle var U1")
  expect_manual_row_approx(nle, "var\\(Residual\\)", c(59.27073, 18.21298), tol = 0.5, label = "nle var res")

  nlf <- manual_section(res, "NLF_BEGIN")
  expect_manual_row_approx(nlf, "log likelihood\\s*=", -130.90177, tol = 0.1, label = "nlf ll")
  expect_manual_row_approx(nlf, "var\\(U1\\)", c(1180.097, 775.0821), tol = 5.0, label = "nlf var U1")
  expect_manual_row_approx(nlf, "var\\(Residual\\)", c(56.07332, 16.20294), tol = 0.5, label = "nlf var res")
})
