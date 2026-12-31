# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtgee postestimation
# https://www.stata.com/manuals/xtxtgeepostestimation.pdf
#
# Example 1: nlswork2.dta — `estat wcorrelation` after exchangeable and
#   unstructured Gaussian/identity GEE models.
# Example 2: union.dta — `estat wcorrelation, format(%8.4f)` after
#   exchangeable and unstructured Binomial/probit GEE models.
# Example 3: airacc.dta (20 airlines) and airacc2.dta (400 airlines) —
#   `estat wcorrelation` after exchangeable and unstructured Poisson/log GEE
#   models with `eform offset(lnpm)`.
# Also checks `estat wcorrelation, compact` and documented `predict` options
# (`mu`, `rate`, `pr(n)`, `pr(a,b)`, `xb`, `stdp`, `score`, `nooffset`).

test_that("xtgee postestimation: manual example 1 (nlswork2 estat wcorrelation)", {
  res <- run_manual_example(
    c(
      'use "nlswork2.dta", clear',
      'display "EX1A_START"',
      "xtgee ln_w grade age c.age#c.age",
      "estat wcorrelation",
      "matrix R1A = e(R)",
      'display "R1A_21=" R1A[2,1]',
      'display "R1A_98=" R1A[9,8]',
      'display "EX1A_END"',
      'display "EX1B_START"',
      "xtgee ln_w grade age c.age#c.age, corr(unstructured) nolog",
      "estat wcorrelation",
      "matrix R1B = e(R)",
      'display "R1B_21=" R1B[2,1]',
      'display "R1B_32=" R1B[3,2]',
      'display "R1B_65=" R1B[6,5]',
      'display "R1B_76=" R1B[7,6]',
      'display "R1B_87=" R1B[8,7]',
      'display "R1B_97=" R1B[9,7]',
      'display "R1B_98=" R1B[9,8]',
      'display "EX1B_CHI2=" e(chi2)',
      'display "EX1B_PHI=" e(phi)',
      'display "EX1B_END"'
    ),
    data = "nlswork2"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1a <- manual_section(res, "EX1A_START", "EX1A_END")
  expect_manual_output_match(ex1a, "Estimated within-idcode correlation matrix R:")
  expect_manual_row_approx(ex1a, "^\\s*r2\\s+", c(0.4851356, 1), tol = 1e-4, label = "ex1a r2")
  expect_manual_row_approx(ex1a, "^\\s*r6\\s+",
    c(rep(0.4851356, 5), 1), tol = 1e-4, label = "ex1a r6")
  expect_manual_row_approx(ex1a, "^\\s*r9\\s+",
    rep(0.4851356, 6), occurrence = 1, tol = 1e-4, label = "ex1a r9 c1-c6")
  expect_manual_num_approx(ex1a, "R1A_21", 0.4851356, tol = 1e-4)
  expect_manual_num_approx(ex1a, "R1A_98", 0.4851356, tol = 1e-4)

  ex1b <- manual_section(res, "EX1B_START", "EX1B_END")
  expect_manual_output_match(ex1b, "Group and time vars:\\s+idcode year")
  expect_manual_output_match(ex1b, "Correlation:\\s+unstructured")
  expect_manual_output_match(ex1b, "Wald chi2\\(3\\)\\s*=\\s*2405\\.20")
  expect_manual_output_match(ex1b, "Scale parameter\\s*=\\s*\\.1418513\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex1b, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0720684, 0.002151, 33.50, 0.000, 0.0678525, 0.0762843), tol = 1e-3, label = "ex1b grade")
  expect_manual_row_approx(ex1b, "^\\s*age\\s*[|│]?\\s*",
    c(0.1008095, 0.0081471, 12.37, 0.000, 0.0848416, 0.1167775), tol = 1e-3, label = "ex1b age")
  expect_manual_row_approx(ex1b, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0015104, 0.0001617, -9.34, 0.000, -0.0018272, -0.0011936), tol = 1e-3, label = "ex1b c.age#c.age")
  expect_manual_row_approx(ex1b, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.8645484, 0.1009488, -8.56, 0.000, -1.062404, -0.6666923), tol = 1e-3, label = "ex1b _cons")

  expect_manual_output_match(ex1b, "Estimated within-idcode correlation matrix R:")
  expect_manual_row_approx(ex1b, "^\\s*r2\\s+", c(0.4354838, 1), tol = 1e-4, label = "ex1b r2")
  expect_manual_row_approx(ex1b, "^\\s*r3\\s+", c(0.4280248, 0.5597329, 1), tol = 1e-4, label = "ex1b r3")
  expect_manual_row_approx(ex1b, "^\\s*r4\\s+", c(0.3772342, 0.5012129, 0.5475113, 1), tol = 1e-4, label = "ex1b r4")
  expect_manual_row_approx(ex1b, "^\\s*r5\\s+", c(0.4031433, 0.5301403, 0.502668, 0.6216227, 1), tol = 1e-4, label = "ex1b r5")
  expect_manual_row_approx(ex1b, "^\\s*r6\\s+", c(0.3663686, 0.4519138, 0.4783186, 0.5685009, 0.7306005, 1), tol = 1e-4, label = "ex1b r6")
  expect_manual_row_approx(ex1b, "^\\s*r7\\s+", c(0.2819915, 0.3605743, 0.3918118, 0.4012104, 0.4642561, 0.50219), tol = 1e-4, label = "ex1b r7 c1-c6")
  expect_manual_row_approx(ex1b, "^\\s*r8\\s+", c(0.3162028, 0.3445668, 0.4285424, 0.4389241, 0.4696792, 0.5222537), tol = 1e-4, label = "ex1b r8 c1-c6")
  expect_manual_row_approx(ex1b, "^\\s*r9\\s+", c(0.2148737, 0.3078491, 0.3337292, 0.3584013, 0.4865802, 0.4613128), tol = 1e-4, label = "ex1b r9 c1-c6")

  expect_manual_num_approx(ex1b, "R1B_21", 0.4354838, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_32", 0.5597329, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_65", 0.7306005, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_76", 0.50219, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_87", 0.6475654, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_97", 0.5791417, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R1B_98", 0.7386595, tol = 1e-4)
  expect_manual_num_approx(ex1b, "EX1B_CHI2", 2405.20, tol = 1e-2)
  expect_manual_num_approx(ex1b, "EX1B_PHI", 0.1418513, tol = 1e-5)
})

test_that("xtgee postestimation: manual example 2 (union probit estat wcorrelation)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "EX2A_START"',
      "xtgee union age grade i.not_smsa south##c.year, family(binomial) link(probit)",
      "estat wcorrelation, format(%8.4f)",
      "matrix R2A = e(R)",
      'display "R2A_21=" R2A[2,1]',
      'display "R2A_1211=" R2A[12,11]',
      'display "EX2A_CHI2=" e(chi2)',
      'display "EX2A_END"',
      'display "EX2B_START"',
      "xtgee union age grade i.not_smsa south##c.year, family(binomial) link(probit) corr(unstructured) nolog",
      "estat wcorrelation, format(%8.4f)",
      "matrix R2B = e(R)",
      'display "R2B_21=" R2B[2,1]',
      'display "R2B_87=" R2B[8,7]',
      'display "R2B_98=" R2B[9,8]',
      'display "R2B_108=" R2B[10,8]',
      'display "R2B_109=" R2B[10,9]',
      'display "R2B_118=" R2B[11,8]',
      'display "R2B_119=" R2B[11,9]',
      'display "R2B_1110=" R2B[11,10]',
      'display "R2B_128=" R2B[12,8]',
      'display "R2B_129=" R2B[12,9]',
      'display "R2B_1210=" R2B[12,10]',
      'display "R2B_1211=" R2B[12,11]',
      'display "EX2B_CHI2=" e(chi2)',
      'display "EX2B_END"'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  # (2a) exchangeable probit
  ex2a <- manual_section(res, "EX2A_START", "EX2A_END")
  expect_manual_output_match(ex2a, "GEE population-averaged model\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(ex2a, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(ex2a, "Family:\\s+Binomial")
  expect_manual_output_match(ex2a, "Link:\\s+Probit\\s+min\\s*=\\s*1")
  expect_manual_output_match(ex2a, "Correlation:\\s+exchangeable\\s+avg\\s*=\\s*5\\.9")
  expect_manual_output_match(ex2a, "Wald chi2\\(6\\)\\s*=\\s*242\\.57")
  expect_manual_output_match(ex2a, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex2a, "^\\s*age\\s*[|│]?\\s*",
    c(0.0089699, 0.0053208, 1.69, 0.092, -0.0014586, 0.0193985), tol = 1e-3, label = "ex2a age")
  expect_manual_row_approx(ex2a, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0333174, 0.0062352, 5.34, 0.000, 0.0210966, 0.0455382), tol = 1e-3, label = "ex2a grade")
  expect_manual_row_approx(ex2a, "^\\s*1\\.not_smsa\\s*[|│]?\\s*",
    c(-0.0715717, 0.027543, -2.60, 0.009, -0.1255551, -0.0175884), tol = 1e-3, label = "ex2a 1.not_smsa")
  expect_manual_row_approx(ex2a, "^\\s*(?:1\\.south|1)\\s*[|│]?\\s*",
    c(-1.017368, 0.207931, -4.89, 0.000, -1.424905, -0.6098308), tol = 1e-3, label = "ex2a 1.south")
  expect_manual_row_approx(ex2a, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0062708, 0.0055314, -1.13, 0.257, -0.0171122, 0.0045706), tol = 1e-3, label = "ex2a year")
  expect_manual_output_match(ex2a, "south#c\\.year")
  expect_manual_row_approx(ex2a, "^\\s*(?:1\\.south#c\\.year|1)\\s*[|│]?\\s*",
    c(0.0086294, 0.00258, 3.34, 0.001, 0.0035727, 0.013686), tol = 1e-3, label = "ex2a 1.south#c.year")
  expect_manual_row_approx(ex2a, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.8670997, 0.294771, -2.94, 0.003, -1.44484, -0.2893592), tol = 1e-3, label = "ex2a _cons")
  expect_manual_output_match(ex2a, "Estimated within-idcode correlation matrix R:")
  expect_manual_row_approx(ex2a, "^\\s*r2\\s+", c(0.4615, 1.0000), tol = 1e-4, label = "ex2a r2")
  expect_manual_row_approx(ex2a, "^\\s*r12\\s+", rep(0.4615, 7), tol = 1e-4, label = "ex2a r12 c1-c7")
  expect_manual_num_approx(ex2a, "R2A_21", 0.4615, tol = 1e-4)
  expect_manual_num_approx(ex2a, "R2A_1211", 0.4615, tol = 1e-4)
  expect_manual_num_approx(ex2a, "EX2A_CHI2", 242.57, tol = 1e-2)

  # (2b) unstructured probit
  ex2b <- manual_section(res, "EX2B_START", "EX2B_END")
  expect_manual_output_match(ex2b, "Group and time vars:\\s+idcode year")
  expect_manual_output_match(ex2b, "Correlation:\\s+unstructured")
  expect_manual_output_match(ex2b, "Wald chi2\\(6\\)\\s*=\\s*198\\.45")
  expect_manual_output_match(ex2b, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex2b, "^\\s*age\\s*[|│]?\\s*",
    c(0.0096612, 0.0053366, 1.81, 0.070, -0.0007984, 0.0201208), tol = 1e-3, label = "ex2b age")
  expect_manual_row_approx(ex2b, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0352762, 0.0065621, 5.38, 0.000, 0.0224148, 0.0481377), tol = 1e-3, label = "ex2b grade")
  expect_manual_row_approx(ex2b, "^\\s*1\\.not_smsa\\s*[|│]?\\s*",
    c(-0.093073, 0.0291971, -3.19, 0.001, -0.1502983, -0.0358478), tol = 1e-3, label = "ex2b 1.not_smsa")
  expect_manual_row_approx(ex2b, "^\\s*(?:1\\.south|1)\\s*[|│]?\\s*",
    c(-1.028526, 0.278802, -3.69, 0.000, -1.574968, -0.4820839), tol = 1e-3, label = "ex2b 1.south")
  expect_manual_row_approx(ex2b, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0088187, 0.005719, -1.54, 0.123, -0.0200278, 0.0023904), tol = 1e-3, label = "ex2b year")
  expect_manual_output_match(ex2b, "south#c\\.year")
  expect_manual_row_approx(ex2b, "^\\s*(?:1\\.south#c\\.year|1)\\s*[|│]?\\s*",
    c(0.0089824, 0.0034865, 2.58, 0.010, 0.002149, 0.0158158), tol = 1e-3, label = "ex2b 1.south#c.year")
  expect_manual_row_approx(ex2b, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.7306192, 0.316757, -2.31, 0.021, -1.351451, -0.109787), tol = 1e-3, label = "ex2b _cons")

  expect_manual_row_approx(ex2b, "^\\s*r2\\s+", c(0.6667, 1.0000), tol = 1e-4, label = "ex2b r2")
  expect_manual_row_approx(ex2b, "^\\s*r3\\s+", c(0.6151, 0.6523, 1.0000), tol = 1e-4, label = "ex2b r3")
  expect_manual_row_approx(ex2b, "^\\s*r4\\s+", c(0.5268, 0.5717, 0.6101, 1.0000), tol = 1e-4, label = "ex2b r4")
  expect_manual_row_approx(ex2b, "^\\s*r5\\s+", c(0.3309, 0.3669, 0.4005, 0.4783, 1.0000), tol = 1e-4, label = "ex2b r5")
  expect_manual_row_approx(ex2b, "^\\s*r6\\s+", c(0.3000, 0.3706, 0.4237, 0.4562, 0.6426, 1.0000), tol = 1e-4, label = "ex2b r6")
  expect_manual_row_approx(ex2b, "^\\s*r7\\s+", c(0.2995, 0.3568, 0.3851, 0.4279, 0.4931, 0.6384, 1.0000), tol = 1e-4, label = "ex2b r7")
  expect_manual_row_approx(ex2b, "^\\s*r8\\s+", c(0.2759, 0.3021, 0.3225, 0.3751, 0.4682, 0.5597, 0.7009), tol = 1e-4, label = "ex2b r8 c1-c7")
  expect_manual_row_approx(ex2b, "^\\s*r9\\s+", c(0.2989, 0.2981, 0.3021, 0.3806, 0.4605, 0.5068, 0.6090), tol = 1e-4, label = "ex2b r9 c1-c7")
  expect_manual_row_approx(ex2b, "^\\s*r10\\s+", c(0.2285, 0.2597, 0.2748, 0.3637, 0.3981, 0.4909, 0.5889), tol = 1e-4, label = "ex2b r10 c1-c7")
  expect_manual_row_approx(ex2b, "^\\s*r11\\s+", c(0.2325, 0.2289, 0.2696, 0.3246, 0.3551, 0.4426, 0.5103), tol = 1e-4, label = "ex2b r11 c1-c7")
  expect_manual_row_approx(ex2b, "^\\s*r12\\s+", c(0.2359, 0.2351, 0.2544, 0.3134, 0.3474, 0.3822, 0.4788), tol = 1e-4, label = "ex2b r12 c1-c7")

  expect_manual_num_approx(ex2b, "R2B_21", 0.6667, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_87", 0.7009, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_98", 0.6714, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_108", 0.5973, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_109", 0.6325, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_118", 0.5625, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_119", 0.5756, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_1110", 0.5738, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_128", 0.4999, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_129", 0.5412, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_1210", 0.5329, tol = 1e-4)
  expect_manual_num_approx(ex2b, "R2B_1211", 0.6428, tol = 1e-4)
  expect_manual_num_approx(ex2b, "EX2B_CHI2", 198.45, tol = 1e-2)
})

test_that("xtgee postestimation: manual example 3 (airacc and airacc2 Poisson IRR)", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "generate lnpm = ln(pmiles)",
      'display "EX3A_START"',
      "xtgee i_cnt inprog, family(poisson) eform offset(lnpm) nolog",
      "estat wcorrelation",
      'display "EX3A_END"',
      'display "EX3B_START"',
      "xtgee i_cnt inprog, family(poisson) eform offset(lnpm) corr(unstructured) nolog",
      "estat wcorrelation",
      'display "EX3B_END"',
      'use "airacc2.dta", clear',
      'display "EX3C_START"',
      "xtgee i_cnt inprog, family(poisson) eform offset(lnpm) nolog",
      "estat wcorrelation",
      'display "EX3C_END"',
      'display "EX3D_START"',
      "xtgee i_cnt inprog, family(poisson) corr(unstructured) eform offset(lnpm) nolog",
      "estat wcorrelation",
      'display "EX3D_END"'
    ),
    data = c("airacc", "airacc2")
  )

  expect_identical(res$status, 0L, info = res$output)

  # (3a) airacc exchangeable
  ex3a <- manual_section(res, "EX3A_START", "EX3A_END")
  expect_manual_output_match(ex3a, "GEE population-averaged model\\s+Number of obs\\s*=\\s*80")
  expect_manual_output_match(ex3a, "Group variable:\\s+airline\\s+Number of groups\\s*=\\s*20")
  expect_manual_output_match(ex3a, "Family:\\s+Poisson")
  expect_manual_output_match(ex3a, "Link:\\s+Log\\s+min\\s*=\\s*4")
  expect_manual_output_match(ex3a, "Correlation:\\s+exchangeable\\s+avg\\s*=\\s*4\\.0")
  expect_manual_output_match(ex3a, "Wald chi2\\(1\\)\\s*=\\s*5\\.27")
  expect_manual_output_match(ex3a, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0217")
  expect_manual_output_match(ex3a, "\\bIRR\\b")
  expect_manual_row_approx(ex3a, "^\\s*inprog\\s*[|│]?\\s*",
    c(0.9059936, 0.0389528, -2.30, 0.022, 0.8327758, 0.9856487), tol = 1e-3, label = "ex3a inprog")
  expect_manual_row_approx(ex3a, "^\\s*_cons\\s*[|│]?\\s*",
    c(0.0080065, 0.0002912, -132.71, 0.000, 0.0074555, 0.0085981), tol = 1e-3, label = "ex3a _cons")
  expect_manual_output_match(ex3a, "lnpm\\s*[|│]?\\s*1\\s+\\(offset\\)")
  expect_manual_output_match(ex3a, "baseline incidence rate")
  expect_manual_output_match(ex3a, "Estimated within-airline correlation matrix R:")
  expect_manual_row_approx(ex3a, "^\\s*r2\\s+", c(0.4606406, 1), tol = 1e-4, label = "ex3a r2")
  expect_manual_row_approx(ex3a, "^\\s*r3\\s+", c(0.4606406, 0.4606406, 1), tol = 1e-4, label = "ex3a r3")
  expect_manual_row_approx(ex3a, "^\\s*r4\\s+", c(0.4606406, 0.4606406, 0.4606406, 1), tol = 1e-4, label = "ex3a r4")

  # (3b) airacc unstructured
  ex3b <- manual_section(res, "EX3B_START", "EX3B_END")
  expect_manual_output_match(ex3b, "Group and time vars:\\s+airline time")
  expect_manual_output_match(ex3b, "Correlation:\\s+unstructured")
  expect_manual_output_match(ex3b, "Wald chi2\\(1\\)\\s*=\\s*0\\.36")
  expect_manual_output_match(ex3b, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.5496")
  expect_manual_row_approx(ex3b, "^\\s*inprog\\s*[|│]?\\s*",
    c(0.9791082, 0.0345486, -0.60, 0.550, 0.9136826, 1.049219), tol = 1e-3, label = "ex3b inprog")
  expect_manual_row_approx(ex3b, "^\\s*_cons\\s*[|│]?\\s*",
    c(0.0078716, 0.0002787, -136.82, 0.000, 0.0073439, 0.0084373), tol = 1e-3, label = "ex3b _cons")
  expect_manual_output_match(ex3b, "lnpm\\s*[|│]?\\s*1\\s+\\(offset\\)")
  expect_manual_row_approx(ex3b, "^\\s*r2\\s+", c(0.5700298, 1), tol = 1e-4, label = "ex3b r2")
  expect_manual_row_approx(ex3b, "^\\s*r3\\s+", c(0.716356, 0.4192126, 1), tol = 1e-4, label = "ex3b r3")
  expect_manual_row_approx(ex3b, "^\\s*r4\\s+", c(0.2383264, 0.3839863, 0.3521287, 1), tol = 1e-4, label = "ex3b r4")

  # (3c) airacc2 exchangeable
  ex3c <- manual_section(res, "EX3C_START", "EX3C_END")
  expect_manual_output_match(ex3c, "GEE population-averaged model\\s+Number of obs\\s*=\\s*1,600")
  expect_manual_output_match(ex3c, "Group variable:\\s+airline\\s+Number of groups\\s*=\\s*400")
  expect_manual_output_match(ex3c, "Wald chi2\\(1\\)\\s*=\\s*111\\.80")
  expect_manual_output_match(ex3c, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex3c, "^\\s*inprog\\s*[|│]?\\s*",
    c(0.8915304, 0.0096807, -10.57, 0.000, 0.8727571, 0.9107076), tol = 1e-3, label = "ex3c inprog")
  expect_manual_row_approx(ex3c, "^\\s*_cons\\s*[|│]?\\s*",
    c(0.0071357, 0.0000629, -560.57, 0.000, 0.0070134, 0.0072601), tol = 1e-3, label = "ex3c _cons")
  expect_manual_output_match(ex3c, "lnpm\\s*[|│]?\\s*1\\s+\\(offset\\)")
  expect_manual_row_approx(ex3c, "^\\s*r2\\s+", c(0.5291707, 1), tol = 1e-4, label = "ex3c r2")
  expect_manual_row_approx(ex3c, "^\\s*r4\\s+", c(0.5291707, 0.5291707, 0.5291707, 1), tol = 1e-4, label = "ex3c r4")

  # (3d) airacc2 unstructured
  ex3d <- manual_section(res, "EX3D_START", "EX3D_END")
  expect_manual_output_match(ex3d, "Group and time vars:\\s+airline time")
  expect_manual_output_match(ex3d, "Correlation:\\s+unstructured")
  expect_manual_output_match(ex3d, "Wald chi2\\(1\\)\\s*=\\s*113\\.43")
  expect_manual_output_match(ex3d, "Scale parameter\\s*=\\s*1\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex3d, "^\\s*inprog\\s*[|│]?\\s*",
    c(0.8914155, 0.0096208, -10.65, 0.000, 0.8727572, 0.9104728), tol = 1e-3, label = "ex3d inprog")
  expect_manual_row_approx(ex3d, "^\\s*_cons\\s*[|│]?\\s*",
    c(0.0071402, 0.0000628, -561.50, 0.000, 0.0070181, 0.0072645), tol = 1e-3, label = "ex3d _cons")
  expect_manual_output_match(ex3d, "lnpm\\s*[|│]?\\s*1\\s+\\(offset\\)")
  expect_manual_row_approx(ex3d, "^\\s*r2\\s+", c(0.4733189, 1), tol = 1e-4, label = "ex3d r2")
  expect_manual_row_approx(ex3d, "^\\s*r3\\s+", c(0.5240576, 0.5748868, 1), tol = 1e-4, label = "ex3d r3")
  expect_manual_row_approx(ex3d, "^\\s*r4\\s+", c(0.5139748, 0.5048895, 0.5840707, 1), tol = 1e-4, label = "ex3d r4")
})

test_that("xtgee postestimation: estat wcorrelation compact and Poisson predict options", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "generate lnpm = ln(pmiles)",
      "xtgee i_cnt inprog, family(poisson) offset(lnpm) nolog",
      'display "COMPACT_START"',
      "estat wcorrelation, compact",
      'display "COMPACT_END"',
      "predict p_mu",
      "predict p_rate, rate",
      "predict p_munooff, mu nooffset",
      "predict p_xb, xb",
      "predict p_stdp, stdp",
      "predict p_score, score",
      "predict p_pr0, pr(0)",
      "predict p_pr02, pr(0,2)",
      "gen double d_mu = abs(p_mu - exp(p_xb))",
      "gen double d_rate = abs(p_rate - exp(p_xb - lnpm))",
      "gen double d_nooff = abs(p_munooff - p_rate)",
      "gen double d_pr0 = abs(p_pr0 - exp(-p_mu))",
      "gen double d_pr02 = abs(p_pr02 - exp(-p_mu) * (1 + p_mu + p_mu^2 / 2))",
      "quietly summarize d_mu",
      'display "MAX_D_MU=" r(max)',
      "quietly summarize d_rate",
      'display "MAX_D_RATE=" r(max)',
      "quietly summarize d_nooff",
      'display "MAX_D_NOOFF=" r(max)',
      "quietly summarize d_pr0",
      'display "MAX_D_PR0=" r(max)',
      "quietly summarize d_pr02",
      'display "MAX_D_PR02=" r(max)',
      "quietly summarize p_stdp",
      'display "MIN_STDP=" r(min)',
      "quietly summarize p_score",
      'display "SCORE_N=" r(N)'
    ),
    data = "airacc"
  )

  expect_identical(res$status, 0L, info = res$output)
  compact <- manual_section(res, "COMPACT_START", "COMPACT_END")
  expect_manual_output_match(compact, "\\.46064")
  expect_manual_num_approx(res, "MAX_D_MU", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_D_RATE", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_D_NOOFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "MAX_D_PR0", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_D_PR02", 0, tol = 1e-6)
  expect_gt(manual_num(res, "MIN_STDP"), 0)
  expect_manual_num_approx(res, "SCORE_N", 80, tol = 0)
})
