# Stata 19 Multilevel Mixed-Effects Reference Manual — mixed
# https://www.stata.com/manuals/memixed.pdf
#
# Worked examples (Examples 1-16 + REML subsection, incl. StataNow Examples 10-11):
# - Ex 1-3 + REML: pig.dta (RI, RS, UN, REML, lrtest)
# - Ex 4-5: productivity.dta (3-level, repeated levels block-diagonal)
# - Ex 6: childweight.dta (heteroskedastic random slopes, test, lrtest)
# - Ex 7: veneer.dta (residuals(independent, by()))
# - Ex 8: ovary.dta (residuals(ar 2, t()))
# - Ex 9: exercise.dta (residuals(unstructured/exponential, t()))
# - Ex 10 (StataNow): wheatyield.dta (spspherical + nugget, spgaussian, estimates stats)
# - Ex 11 (StataNow): zinc.dta (spexponential, phi0, distptile0)
# - Ex 12: pig.dta (crossed effects)
# - Ex 13: productivity.dta (3-level as 2-level exchangeable R.state)
# - Ex 14: pisa2000.dta (pwscale(size) and pwscale(gk))
# - Ex 15: t43.dta (dfmethod(repeated), replay, dftable(pvalue))
# - Ex 16: veneer.dta (dfmethod(kroger) and dfmethod(satterthwaite))

test_that("ME manual 032 mixed: Examples 1, 2, 3, and REML on pig.dta match manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "EX1_BEGIN"',
      'mixed weight week || id:',
      'estimates store randint',
      'display "EX2_BEGIN"',
      'mixed weight week || id: week',
      'estimates store randslope',
      'display "LR1_BEGIN"',
      'lrtest randslope randint',
      'display "EX3_BEGIN"',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "LR2_BEGIN"',
      'lrtest . randslope',
      'display "REML_BEGIN"',
      'mixed weight week || id: week, reml'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -1014.9268, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*week\\s+", c(6.209896, 0.0390124), tol = 1e-3, label = "ex1 week")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(14.81751, 3.124225), tol = 2e-2, label = "ex1 var cons")
  expect_manual_row_approx(ex1, "var\\(Residual\\)", c(4.383264, 0.3163348), tol = 5e-3, label = "ex1 var res")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 472.65, tol = 0.5, label = "ex1 chibar2")

  ex2 <- manual_section(res, "EX2_BEGIN", "LR1_BEGIN")
  expect_manual_row_approx(ex2, "Wald chi2\\(1\\)\\s*=", 4689.51, tol = 5.0, label = "ex2 Wald")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", -869.03825, tol = 1e-3, label = "ex2 ll")
  expect_manual_row_approx(ex2, "var\\(week\\)", c(0.3680668, 0.0801181), tol = 2e-3, label = "ex2 var week")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(6.756364, 1.543503), tol = 1e-2, label = "ex2 var cons")
  expect_manual_row_approx(ex2, "var\\(Residual\\)", c(1.598811, 0.1233988), tol = 2e-3, label = "ex2 var res")
  expect_manual_row_approx(ex2, "chi2\\(2\\)\\s*=", 764.42, tol = 0.5, label = "ex2 LR chi2")

  lr1 <- manual_section(res, "LR1_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(lr1, "LR chi2\\(1\\)\\s*=", 291.78, tol = 0.5, label = "lr1 chi2")

  ex3 <- manual_section(res, "EX3_BEGIN", "LR2_BEGIN")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -868.96185, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(ex3, "var\\(week\\)", c(0.3715251, 0.0812958), tol = 2e-3, label = "ex3 var week")
  expect_manual_row_approx(ex3, "cov\\(week,_cons\\)", c(-0.0984378, 0.2545767), tol = 2e-3, label = "ex3 cov")

  lr2 <- manual_section(res, "LR2_BEGIN", "REML_BEGIN")
  expect_manual_row_approx(lr2, "LR chi2\\(1\\)\\s*=", 0.15, tol = 0.02, label = "lr2 chi2")
  expect_manual_row_approx(lr2, "Prob > chi2\\s*=", 0.6959, tol = 5e-3, label = "lr2 p")

  rm <- manual_section(res, "REML_BEGIN")
  expect_manual_row_approx(rm, "Log restricted-likelihood\\s*=", -870.51473, tol = 1e-3, label = "reml ll")
  expect_manual_row_approx(rm, "var\\(week\\)", c(0.3764405, 0.0827027), tol = 2e-3, label = "reml var week")
  expect_manual_row_approx(rm, "var\\(_cons\\)", c(6.917604, 1.593247), tol = 1e-2, label = "reml var cons")
})

test_that("ME manual 032 mixed: Examples 4, 5, and 13 productivity.dta match manual", {
  res <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'display "EX4_BEGIN"',
      'mixed gsp private emp hwy water other unemp || region: || state:',
      'display "EX5A_BEGIN"',
      'mixed gsp private emp hwy water other unemp || region: hwy unemp || state:, nolog nogroup nofetable',
      'estimates store prodrc',
      'display "EX5B_BEGIN"',
      'mixed gsp private emp hwy water other unemp || region: hwy unemp, cov(identity) || region: || state:, nolog nogroup nofetable',
      'display "LR5_BEGIN"',
      'lrtest . prodrc',
      'display "EX13_BEGIN"',
      'mixed gsp private emp hwy water other unemp || region: R.state, cov(exchangeable)'
    ),
    data = "productivity"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN", "EX5A_BEGIN")
  expect_manual_row_approx(ex4, "Wald chi2\\(6\\)\\s*=", 18829.06, tol = 20.0, label = "ex4 Wald")
  expect_manual_row_approx(ex4, "Log likelihood\\s*=", 1430.5017, tol = 0.05, label = "ex4 ll")
  expect_manual_row_approx(ex4, "^\\s*private\\s+", c(0.2671484, 0.0212591), tol = 1e-3, label = "ex4 private")
  expect_manual_row_approx(ex4, "^\\s*emp\\s+", c(0.754072, 0.0261868), tol = 1e-3, label = "ex4 emp")
  expect_manual_row_approx(ex4, "var\\(_cons\\)", c(0.0014506, 0.0012995), tol = 5e-4, occurrence = 1L, label = "ex4 region var")
  expect_manual_row_approx(ex4, "var\\(_cons\\)", c(0.0062757, 0.0014871), tol = 5e-4, occurrence = 2L, label = "ex4 state var")
  expect_manual_row_approx(ex4, "var\\(Residual\\)", c(0.0013461, 0.0000689), tol = 2e-4, label = "ex4 res var")
  expect_manual_row_approx(ex4, "chi2\\(2\\)\\s*=", 1154.73, tol = 1.0, label = "ex4 LR")

  ex5a <- manual_section(res, "EX5A_BEGIN", "EX5B_BEGIN")
  expect_manual_row_approx(ex5a, "Log likelihood\\s*=", 1447.6787, tol = 0.05, label = "ex5a ll")
  expect_manual_row_approx(ex5a, "var\\(Residual\\)", c(0.0012469, 0.0000643), tol = 2e-4, label = "ex5a res var")

  ex5b <- manual_section(res, "EX5B_BEGIN", "LR5_BEGIN")
  expect_manual_row_approx(ex5b, "Log likelihood\\s*=", 1447.6784, tol = 0.05, label = "ex5b ll")

  lr5 <- manual_section(res, "LR5_BEGIN", "EX13_BEGIN")
  expect_manual_row_approx(lr5, "LR chi2\\(1\\)\\s*=", 0.00, tol = 0.05, label = "lr5 chi2")

  ex13 <- manual_section(res, "EX13_BEGIN")
  expect_manual_row_approx(ex13, "Log likelihood\\s*=", 1430.5017, tol = 0.05, label = "ex13 ll")
  expect_manual_row_approx(ex13, "var\\(R\\.state\\)", c(0.0077263, 0.0017926), tol = 5e-4, label = "ex13 var")
  expect_manual_row_approx(ex13, "cov\\(R\\.state\\)", c(0.0014506, 0.0012995), tol = 5e-4, label = "ex13 cov")
})

test_that("ME manual 032 mixed: Example 6 childweight.dta heteroskedastic random slopes matches manual", {
  res <- run_manual_example(
    c(
      'use "childweight.dta", clear',
      'display "M1_BEGIN"',
      'mixed weight age c.age#c.age || id: age, nolog',
      'display "M2_BEGIN"',
      'mixed weight ibn.girl i.girl#c.age c.age#c.age, noconstant nofvlabel || id: age, nolog',
      'estimates store homoskedastic',
      'display "TEST_BEGIN"',
      'test 0.girl#c.age = 1.girl#c.age',
      'display "M3_BEGIN"',
      'mixed weight ibn.girl i.girl#c.age c.age#c.age, noconstant nofvlabel || id: ibn.girl i.girl#c.age, noconstant nolog nofetable',
      'estimates store heteroskedastic',
      'display "LR_BEGIN"',
      'lrtest homoskedastic heteroskedastic'
    ),
    data = "childweight"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M2_BEGIN")
  expect_manual_row_approx(m1, "Log likelihood\\s*=", -258.51915, tol = 0.02, label = "m1 ll")
  expect_manual_row_approx(m1, "var\\(age\\)", c(0.2987207, 0.0827569), tol = 3e-3, label = "m1 var age")
  expect_manual_row_approx(m1, "var\\(_cons\\)", c(0.5023857, 0.141263), tol = 3e-3, label = "m1 var cons")

  m2 <- manual_section(res, "M2_BEGIN", "TEST_BEGIN")
  expect_manual_row_approx(m2, "Log likelihood\\s*=", -253.182, tol = 0.02, label = "m2 ll")

  tst <- manual_section(res, "TEST_BEGIN", "M3_BEGIN")
  expect_manual_row_approx(tst, "chi2\\(\\s*1\\)\\s*=", 1.66, tol = 0.05, label = "test chi2")

  m3 <- manual_section(res, "M3_BEGIN", "LR_BEGIN")
  expect_manual_row_approx(m3, "Log likelihood\\s*=", -248.94752, tol = 0.02, label = "m3 ll")
  expect_manual_row_approx(m3, "var\\(0\\.girl\\)", c(0.3161091, 0.1557911), tol = 5e-3, label = "m3 var 0.girl")
  expect_manual_row_approx(m3, "var\\(1\\.girl\\)", c(0.5798676, 0.1959725), tol = 5e-3, label = "m3 var 1.girl")

  lr <- manual_section(res, "LR_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(2\\)\\s*=", 8.47, tol = 0.1, label = "lr chi2")
})

test_that("ME manual 032 mixed: Examples 7, 8, and 9 residual covariance structures match manual", {
  res_v <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'display "HOM_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog',
      'display "HET_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, residuals(independent, by(followup)) reml nolog'
    ),
    data = "veneer"
  )
  expect_identical(res_v$status, 0L, info = res_v$output)
  vhom <- manual_section(res_v, "HOM_BEGIN", "HET_BEGIN")
  expect_manual_row_approx(vhom, "Log restricted-likelihood\\s*=", -420.92761, tol = 0.02, label = "veneer hom ll")
  vhet <- manual_section(res_v, "HET_BEGIN")
  expect_manual_row_approx(vhet, "Log restricted-likelihood\\s*=", -420.4576, tol = 0.02, label = "veneer het ll")
  expect_manual_row_approx(vhet, "3 months: var\\(e\\)", c(61.36785, 18.38913), tol = 0.2, label = "var 3m")
  expect_manual_row_approx(vhet, "6 months: var\\(e\\)", c(36.42861, 14.97501), tol = 0.2, label = "var 6m")

  res_o <- run_manual_example(
    c(
      'use "ovary.dta", clear',
      'mixed follicles sin1 cos1 || mare:, residuals(ar 2, t(time)) reml nolog'
    ),
    data = "ovary"
  )
  expect_identical(res_o$status, 0L, info = res_o$output)
  expect_manual_row_approx(res_o, "Wald chi2\\(2\\)\\s*=", 34.72, tol = 0.2, label = "ovary Wald")
  expect_manual_row_approx(res_o, "Log restricted-likelihood\\s*=", -772.59855, tol = 0.05, label = "ovary ll")
  expect_manual_row_approx(res_o, "phi1\\s+", c(0.5386103, 0.0624897), tol = 5e-3, label = "ar1")
  expect_manual_row_approx(res_o, "phi2\\s+", c(0.1446711, 0.0632039), tol = 5e-3, label = "ar2")
  expect_manual_row_approx(res_o, "var\\(e\\)", c(14.25103, 2.435226), tol = 0.1, label = "ovary var e")

  res_e <- run_manual_example(
    c(
      'use "exercise.dta", clear',
      'keep if inlist(day, 0, 4, 6, 8, 12)',
      'display "UN_BEGIN"',
      'mixed strength i.program##i.day || id:, noconstant residuals(unstructured, t(day)) nolog',
      'estimates store unstructured',
      'display "EXP_BEGIN"',
      'mixed strength i.program##i.day || id:, noconstant residuals(exponential, t(day)) nolog nofetable',
      'display "LR_BEGIN"',
      'lrtest unstructured .'
    ),
    data = "exercise"
  )
  expect_identical(res_e$status, 0L, info = res_e$output)
  eu <- manual_section(res_e, "UN_BEGIN", "EXP_BEGIN")
  expect_manual_row_approx(eu, "Log likelihood\\s*=", -296.58215, tol = 0.1, label = "ex9 un ll")
  expect_manual_row_approx(eu, "var\\(e0\\)", c(9.145655, 2.12623), tol = 0.05, label = "var e0")
  ee <- manual_section(res_e, "EXP_BEGIN", "LR_BEGIN")
  expect_manual_row_approx(ee, "Log likelihood\\s*=", -307.83324, tol = 0.1, label = "ex9 exp ll")
  expect_manual_row_approx(ee, "rho\\s+", c(0.9786462, 0.0051238), tol = 3e-3, label = "exp rho")
  elr <- manual_section(res_e, "LR_BEGIN")
  expect_manual_row_approx(elr, "LR chi2\\(13\\)\\s*=", 22.50, tol = 0.2, label = "ex9 LR")
})

test_that("ME manual 032 mixed: StataNow Examples 10 and 11 spatial residuals match manual", {
  res_w <- run_manual_example(
    c(
      'use "wheatyield.dta", clear',
      'display "SN_BEGIN"',
      'mixed yield nitrogen_c rainfall_c || farmid:, residuals(spspherical, coordinates(x y) nugget) nolog reml',
      'estimates store spher_nug',
      'display "S_BEGIN"',
      'mixed yield nitrogen_c rainfall_c || farmid:, residuals(spspherical, coordinates(x y)) nolog reml',
      'estimates store spher',
      'display "G_BEGIN"',
      'mixed yield nitrogen_c rainfall_c || farmid:, residuals(spgaussian, coordinates(x y)) nolog reml',
      'estimates store gauss',
      'display "STATS_BEGIN"',
      'estimates stats spher_nug spher gauss'
    ),
    data = "wheatyield"
  )
  expect_identical(res_w$status, 0L, info = res_w$output)
  sn <- manual_section(res_w, "SN_BEGIN", "S_BEGIN")
  expect_manual_row_approx(sn, "Log restricted-likelihood\\s*=", -452.51046, tol = 0.1, label = "spher_nug ll")
  expect_manual_row_approx(sn, "Range\\s+", c(109.2307, 10.80181), tol = 1.0, label = "spher_nug Range")
  expect_manual_row_approx(sn, "Nugget\\s+", c(0.3861334, 0.0704936), tol = 1e-2, label = "spher_nug Nugget")
  sp <- manual_section(res_w, "S_BEGIN", "G_BEGIN")
  expect_manual_row_approx(sp, "Log restricted-likelihood\\s*=", -465.41807, tol = 0.1, label = "spher ll")
  expect_manual_row_approx(sp, "Range\\s+", c(72.49896, 3.894097), tol = 1.0, label = "spher Range")
  ga <- manual_section(res_w, "G_BEGIN", "STATS_BEGIN")
  expect_manual_row_approx(ga, "Log restricted-likelihood\\s*=", -483.63586, tol = 0.1, label = "gauss ll")
  expect_manual_row_approx(ga, "phi\\s+", c(26.45716, 1.511448), tol = 0.5, label = "gauss phi")

  res_z <- run_manual_example(
    c(
      'use "zinc.dta", clear',
      'display "Z1_BEGIN"',
      'mixed log_zinc dist om || soil:, residual(spexponential, coordinates(x y)) reml',
      'display "Z2_BEGIN"',
      'mixed log_zinc dist om || soil:, noconstant residual(spexponential, coordinates(x y)) reml nolog',
      'display "Z3_BEGIN"',
      'mixed log_zinc dist om || soil:, noconstant residual(spexponential, coordinates(x y) distptile0(15)) reml'
    ),
    data = "zinc"
  )
  expect_identical(res_z$status, 0L, info = res_z$output)
  z2 <- manual_section(res_z, "Z2_BEGIN", "Z3_BEGIN")
  expect_manual_row_approx(z2, "Log restricted-likelihood\\s*=", -74.215434, tol = 0.05, label = "zinc ll")
  expect_manual_row_approx(z2, "phi\\s+", c(133.537, 30.52712), tol = 2.0, label = "zinc phi")
  expect_manual_row_approx(z2, "var\\(e\\)", c(0.2047883, 0.0307949), tol = 5e-3, label = "zinc var e")
})

test_that("ME manual 032 mixed: Examples 12, 14, 15, and 16 match manual", {
  res_ex12 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "EX12_BEGIN"',
      'mixed weight week || _all: R.week || _all: R.id',
      'estimates store crossed',
      'quietly mixed weight week || id:week',
      'display "STATS12_BEGIN"',
      'estimates stats crossed .'
    ),
    data = "pig"
  )
  expect_identical(res_ex12$status, 0L, info = res_ex12$output)
  ex12 <- manual_section(res_ex12, "EX12_BEGIN", "STATS12_BEGIN")
  expect_manual_row_approx(ex12, "Wald chi2\\(1\\)\\s*=", 13258.28, tol = 10.0, label = "ex12 Wald")
  expect_manual_row_approx(ex12, "Log likelihood\\s*=", -1013.824, tol = 1e-2, label = "ex12 ll")
  expect_manual_row_approx(ex12, "^\\s*week\\s+", c(6.209896, 0.0539313), tol = 1e-3, label = "ex12 week")
  expect_manual_row_approx(ex12, "^\\s*_cons\\s+", c(19.35561, 0.6333982), tol = 2e-3, label = "ex12 _cons")
  expect_manual_row_approx(ex12, "var\\(R\\.week\\)", c(0.0849874, 0.0868856), tol = 5e-3, label = "ex12 var R.week")
  expect_manual_row_approx(ex12, "var\\(R\\.id\\)", c(14.83623, 3.126142), tol = 2e-2, label = "ex12 var R.id")
  expect_manual_row_approx(ex12, "var\\(Residual\\)", c(4.297328, 0.3134404), tol = 5e-3, label = "ex12 var res")
  expect_manual_row_approx(ex12, "chi2\\(2\\)\\s*=", 474.85, tol = 0.5, label = "ex12 LR chi2")

  st12 <- manual_section(res_ex12, "STATS12_BEGIN")
  expect_manual_row_approx(st12, "^\\s*Mixed-effects ML regression\\s+", c(432, -1013.824, 5, 2037.648, 2057.99), tol = 0.1, occurrence = 1L, label = "ex12 stats crossed")
  expect_manual_row_approx(st12, "^\\s*Mixed-effects ML regression\\s+", c(432, -869.0383, 5, 1748.077, 1768.419), tol = 0.1, occurrence = 2L, label = "ex12 stats dot")

  res_pisa <- run_manual_example(
    c(
      'use "pisa2000.dta", clear',
      'display "SIZE_BEGIN"',
      'mixed isei female high_school college one_for both_for test_lang [pw=w_fstuwt] || id_school:, pweight(wnrschbw) pwscale(size)',
      'display "GK_BEGIN"',
      'mixed isei female high_school college one_for both_for test_lang [pw=w_fstuwt/wnrschbw] || id_school:, pweight(wnrschbw) pwscale(gk)'
    ),
    data = "pisa2000"
  )
  expect_identical(res_pisa$status, 0L, info = res_pisa$output)
  psz <- manual_section(res_pisa, "SIZE_BEGIN", "GK_BEGIN")
  expect_manual_row_approx(psz, "Wald chi2\\(6\\)\\s*=", 187.23, tol = 1.0, label = "size Wald")
  expect_manual_row_approx(psz, "Log pseudolikelihood\\s*=", -1443093.9, tol = 50.0, label = "size ll")
  expect_manual_row_approx(psz, "var\\(_cons\\)", c(34.69374, 8.574865), tol = 0.5, label = "size var cons")
  pgk <- manual_section(res_pisa, "GK_BEGIN")
  expect_manual_row_approx(pgk, "Wald chi2\\(6\\)\\s*=", 291.37, tol = 1.0, label = "gk Wald")
  expect_manual_row_approx(pgk, "Log pseudolikelihood\\s*=", -7270505.6, tol = 200.0, label = "gk ll")
  expect_manual_row_approx(pgk, "var\\(_cons\\)", c(31.67522, 6.792239), tol = 0.5, label = "gk var cons")

  res_t43 <- run_manual_example(
    c(
      'use "t43.dta", clear',
      'display "REP_BEGIN"',
      'mixed score i.drug || person:, reml dfmethod(repeated)',
      'display "REPLAY_BEGIN"',
      'mixed',
      'display "DFTAB_BEGIN"',
      'mixed, dftable(pvalue) noretable'
    ),
    data = "t43"
  )
  expect_identical(res_t43$status, 0L, info = res_t43$output)
  rp <- manual_section(res_t43, "REP_BEGIN", "REPLAY_BEGIN")
  expect_manual_row_approx(rp, "F\\(3,\\s*12\\.00\\)\\s*=", 24.76, tol = 0.1, label = "t43 F")
  expect_manual_row_approx(rp, "Log restricted-likelihood\\s*=", -49.640099, tol = 1e-2, label = "t43 ll")
  expect_manual_row_approx(rp, "var\\(_cons\\)", c(40.20004, 30.10272), tol = 0.2, label = "t43 var cons")
  expect_manual_row_approx(rp, "var\\(Residual\\)", c(9.399997, 3.837532), tol = 0.05, label = "t43 var res")

  res_ven <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'display "KR_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog dfmethod(kroger)',
      'display "SAT_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog dfmethod(satterthwaite)'
    ),
    data = "veneer"
  )
  expect_identical(res_ven$status, 0L, info = res_ven$output)
  kr <- manual_section(res_ven, "KR_BEGIN", "SAT_BEGIN")
  expect_manual_row_approx(kr, "F\\(4,\\s*27\\.96\\)\\s*=", 1.47, tol = 0.05, label = "kr F")
  sat <- manual_section(res_ven, "SAT_BEGIN")
  expect_manual_row_approx(sat, "F\\(4,\\s*16\\.49\\)\\s*=", 1.87, tol = 0.05, label = "sat F")
})
