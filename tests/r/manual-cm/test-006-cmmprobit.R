# Stata 19 Choice Models Reference Manual — cmmprobit
# https://www.stata.com/manuals/cmcmmprobit.pdf

test_that("CM manual 006 cmmprobit: examples 1-2 default differenced and factor(1)", {
  res <- run_manual_example(
    c(
      'use "travel.dta", clear',
      "list id mode choice travelcost termtime income in 1/12, sepby(id)",
      "cmset id mode",
      "cmtab, choice(choice)",
      'display "EX1_FIT"',
      "cmmprobit choice travelcost termtime, casevars(income)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_MC_PTS=" e(mc_points)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "EX1_COV"',
      "estat covariance",
      'display "EX1_CORR"',
      "estat correlation",
      'display "EX2_FACTOR"',
      "cmmprobit choice travelcost termtime, casevars(income) factor(1)",
      'display "E2_LL=" %16.10f e(ll)',
      'display "EX2_COV"',
      "estat covariance",
      'display "EX2_CORR"',
      "estat correlation"
    ),
    data = "travel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_FIT", "EX1_COV")
  expect_manual_output_match(s1, "Multinomial probit choice model")
  expect_manual_output_match(s1, "Number of obs\\s*=\\s*840")
  expect_manual_output_match(s1, "Number of cases\\s*=\\s*210")
  expect_manual_output_match(s1, "Integration sequence:\\s+Hammersley")
  expect_manual_output_match(s1, "Integration points:\\s+600")
  # E_LL matches Stata 19 to 7 sig figs (-190.093213 vs -190.09322); Wald chi2 differs by 0.015 (0.05%) from GHK FD Hessian rounding.
  expect_manual_output_match(s1, "Wald chi2\\(5\\)\\s*=")
  expect_manual_num_approx(s1, "E_CHI2", 32.16, tol = 0.05)
  expect_manual_output_match(s1, "Log simulated-likelihood\\s*=\\s*-190\\.0")
  expect_manual_row_approx(s1, "^\\s*travelcost\\s+", c(-0.0097691, 0.0027817), tol = 0.002)
  expect_manual_row_approx(s1, "^\\s*termtime\\s+", c(-0.0377086, 0.0093869), tol = 0.005)
  expect_manual_output_match(s1, "Air\\s+\\(base alternative\\)")
  expect_manual_row_approx(s1, "^\\s*income\\s+", c(-0.0292031, 0.0089218), tol = 0.003)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(0.561912, 0.3945781), tol = 0.03)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(-0.0572901, 0.4789444), tol = 0.03)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(-1.832941, 0.8171904), tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*/lnl2_2\\s+", c(-0.5490422, 0.3889427), tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*/lnl3_3\\s+", c(-0.6018061, 0.3355375), tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*/l2_1\\s+", c(1.132598, 0.2125209), tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*/l3_1\\s+", c(0.971829, 0.2350542), tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*/l3_2\\s+", c(0.5201047, 0.2851798), tol = 0.05)
  expect_equal(manual_tag(s1, "E_CMD"), "cmmprobit")
  expect_equal(manual_num(s1, "E_N"), 840)
  expect_equal(manual_num(s1, "E_N_CASE"), 210)
  expect_equal(manual_num(s1, "E_MC_PTS"), 600)
  expect_manual_num_approx(s1, "E_LL", -190.09322, tol = 0.3)

  scov1 <- manual_section(res, "EX1_COV", "EX1_CORR")
  expect_manual_row_approx(scov1, "^\\s*Train\\s+", 2, tol = 1e-4)
  expect_manual_row_approx(scov1, "^\\s*Bus\\s+", c(1.601736, 1.616288), tol = 0.08)
  expect_manual_row_approx(scov1, "^\\s*Car\\s+", c(1.374374, 1.401054, 1.515069), tol = 0.08)

  scor1 <- manual_section(res, "EX1_CORR", "EX2_FACTOR")
  expect_manual_row_approx(scor1, "^\\s*Train\\s+", 1.0000, tol = 1e-4)
  expect_manual_row_approx(scor1, "^\\s*Bus\\s+", c(0.8909, 1.0000), tol = 0.03)
  expect_manual_row_approx(scor1, "^\\s*Car\\s+", c(0.7895, 0.8953, 1.0000), tol = 0.03)

  s2 <- manual_section(res, "EX2_FACTOR", "EX2_COV")
  expect_manual_num_approx(s2, "E2_LL", -196.85472, tol = 0.3)
  expect_manual_row_approx(s2, "^\\s*travelcost\\s+", c(-0.0093706, 0.0036333), tol = 0.002)
  expect_manual_row_approx(s2, "^\\s*termtime\\s+", c(-0.0593265, 0.0064585), tol = 0.005)
  expect_manual_row_approx(s2, "^\\s*/c1_2\\s+", c(1.182696, 0.3061336), tol = 0.05)
  expect_manual_row_approx(s2, "^\\s*/c1_3\\s+", c(1.228152, 0.3404839), tol = 0.05)

  scov2 <- manual_section(res, "EX2_COV", "EX2_CORR")
  expect_manual_row_approx(scov2, "^\\s*Train\\s+", 2, tol = 1e-4)
  expect_manual_row_approx(scov2, "^\\s*Bus\\s+", c(1.182696, 2.398771), tol = 0.08)
  expect_manual_row_approx(scov2, "^\\s*Car\\s+", c(1.228152, 1.452531, 2.508358), tol = 0.08)

  scor2 <- manual_section(res, "EX2_CORR")
  expect_manual_row_approx(scor2, "^\\s*Bus\\s+", c(0.5400, 1.0000), tol = 0.03)
  expect_manual_row_approx(scor2, "^\\s*Car\\s+", c(0.5483, 0.5922, 1.0000), tol = 0.03)
})

test_that("CM manual 006 cmmprobit: examples 3-5 structural, exchangeable, constraints, pattern", {
  res <- run_manual_example(
    c(
      'use "travel.dta", clear',
      "cmset id mode",
      'display "EX3_STRUCT"',
      "cmmprobit choice travelcost termtime, casevars(income) structural",
      "estimates store full",
      'display "EX3_COV"',
      "estat covariance",
      "return list",
      "matrix cov = r(cov)",
      "matrix M = (1,-1,0,0 \\ 1,0,-1,0 \\ 1,0,0,-1)",
      "matrix cov1 = M*cov*M'",
      "matrix list cov1",
      'display "EX4_EXCH"',
      "cmmprobit choice travelcost termtime, casevars(income) correlation(exchangeable)",
      'display "EX4_COV"',
      "estat covariance",
      'display "EX4_CORR"',
      "estat correlation",
      'display "EX4_LR"',
      "lrtest full .",
      'display "LR_CHI2=" %12.6f r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" %12.6f r(p)',
      'display "EX4_CNS"',
      "constraint 1 [atanhr3_2]_cons = [atanhr4_2]_cons",
      "constraint 2 [atanhr3_2]_cons = [atanhr4_3]_cons",
      "cmmprobit choice travelcost termtime, casevars(income) constraints(1 2) structural",
      'display "EX5_PAT"',
      "matrix corpat = J(4, 4, .)",
      "matrix corpat[3,2] = 1",
      "matrix corpat[4,3] = 1",
      "matrix corpat[4,2] = 2",
      "matrix list corpat",
      "cmmprobit choice travelcost termtime, casevars(income) correlation(pattern corpat)",
      'display "EX5_COV"',
      "estat covariance",
      'display "EX5_CORR"',
      "estat correlation"
    ),
    data = "travel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s3 <- manual_section(res, "EX3_STRUCT", "EX3_COV")
  expect_manual_output_match(s3, "Log simulated-likelihood\\s*=\\s*-190\\.0")
  expect_manual_row_approx(s3, "^\\s*/lnsigma3\\s+", c(-0.2422848, 0.492656), tol = 0.05)
  expect_manual_row_approx(s3, "^\\s*/lnsigma4\\s+", c(-0.3315386, 0.6489737), tol = 0.06)
  expect_manual_row_approx(s3, "^\\s*/atanhr3_2\\s+", c(1.011829, 0.3874629), tol = 0.05)
  expect_manual_row_approx(s3, "^\\s*/atanhr4_2\\s+", c(0.578313, 0.3936403), tol = 0.05)
  expect_manual_row_approx(s3, "^\\s*/atanhr4_3\\s+", c(0.8904187, 0.5589308), tol = 0.06)
  expect_manual_row_approx(s3, "^\\s*sigma3\\s+", c(0.7848326, 0.3866525), tol = 0.05)
  expect_manual_row_approx(s3, "^\\s*sigma4\\s+", c(0.7178185, 0.4658453), tol = 0.05)
  expect_manual_row_approx(s3, "^\\s*rho3_2\\s+", c(0.7665173, 0.1598096), tol = 0.04)
  expect_manual_row_approx(s3, "^\\s*rho4_2\\s+", c(0.5214382, 0.2866104), tol = 0.04)
  expect_manual_row_approx(s3, "^\\s*rho4_3\\s+", c(0.7116005, 0.2759021), tol = 0.04)

  s3c <- manual_section(res, "EX3_COV", "EX4_EXCH")
  expect_manual_output_match(s3c, "r\\(cov\\)\\s*:\\s*4 x 4")
  expect_manual_row_approx(s3c, "^\\s*Bus\\s+", c(0, 0.6015877, 0.6159622), tol = 0.05)
  expect_manual_row_approx(s3c, "^\\s*Car\\s+", c(0, 0.3742979, 0.4008925, 0.5152634), tol = 0.05)
  expect_manual_row_approx(s3c, "^\\s*r1\\s+", 2, tol = 1e-4)
  expect_manual_row_approx(s3c, "^\\s*r2\\s+", c(1.6015877, 1.6159622), tol = 0.08)
  expect_manual_row_approx(s3c, "^\\s*r3\\s+", c(1.3742979, 1.4008925, 1.5152634), tol = 0.08)

  s4 <- manual_section(res, "EX4_EXCH", "EX4_COV")
  expect_manual_output_match(s4, "Log simulated-likelihood\\s*=\\s*-190\\.4")
  expect_manual_row_approx(s4, "^\\s*/lnsigmaP1\\s+", c(-0.3555, 0.1971535), tol = 0.05)
  expect_manual_row_approx(s4, "^\\s*/lnsigmaP2\\s+", c(-1.308023, 0.8859477), tol = 0.15)
  expect_manual_row_approx(s4, "^\\s*/atanhrP1\\s+", c(1.116886, 0.3764578), tol = 0.08)
  expect_manual_row_approx(s4, "^\\s*rho3_2\\s+", c(0.8064831, 0.131604), tol = 0.04)

  s4cor <- manual_section(res, "EX4_CORR", "EX4_LR")
  expect_manual_row_approx(s4cor, "^\\s*Bus\\s+", c(0.0000, 0.8065, 1.0000), tol = 0.04)
  expect_manual_row_approx(s4cor, "^\\s*Car\\s+", c(0.0000, 0.8065, 0.8065, 1.0000), tol = 0.04)

  s4lr <- manual_section(res, "EX4_LR", "EX4_CNS")
  expect_manual_num_approx(s4lr, "LR_CHI2", 0.74, tol = 0.1)
  expect_equal(manual_num(s4lr, "LR_DF"), 2)
  expect_manual_num_approx(s4lr, "LR_P", 0.6901, tol = 0.05)

  s4cns <- manual_section(res, "EX4_CNS", "EX5_PAT")
  expect_manual_output_match(s4cns, "Log simulated-likelihood\\s*=\\s*-190\\.4")

  s5 <- manual_section(res, "EX5_PAT", "EX5_COV")
  expect_manual_output_match(s5, "Log simulated-likelihood\\s*=\\s*-190\\.1")
  expect_manual_row_approx(s5, "^\\s*/lnsigmaP1\\s+", c(-0.169762, 0.3069501), tol = 0.05)
  expect_manual_row_approx(s5, "^\\s*/lnsigmaP2\\s+", c(-0.2570832, 0.4928909), tol = 0.06)
  expect_manual_row_approx(s5, "^\\s*/atanhrP1\\s+", c(0.9761636, 0.3285363), tol = 0.05)
  expect_manual_row_approx(s5, "^\\s*/atanhrP2\\s+", c(0.5716999, 0.3792762), tol = 0.05)

  s5cov <- manual_section(res, "EX5_COV", "EX5_CORR")
  expect_manual_row_approx(s5cov, "^\\s*Bus\\s+", c(0, 0.6340809, 0.7121092), tol = 0.06)
  expect_manual_row_approx(s5cov, "^\\s*Car\\s+", c(0, 0.3994939, 0.4903372, 0.5979989), tol = 0.06)

  s5cor <- manual_section(res, "EX5_CORR")
  expect_manual_row_approx(s5cor, "^\\s*Bus\\s+", c(0.0000, 0.7514, 1.0000), tol = 0.04)
  expect_manual_row_approx(s5cor, "^\\s*Car\\s+", c(0.0000, 0.5166, 0.7514, 1.0000), tol = 0.04)
})
