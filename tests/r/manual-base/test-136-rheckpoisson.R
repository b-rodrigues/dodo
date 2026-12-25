# Stata 19 Base Reference Manual — heckpoisson
# https://www.stata.com/manuals/rheckpoisson.pdf
#
# Example 1 fits a Poisson model with endogenous sample selection on patent.dta:
#   tabulate npatents applied, missing
#   heckpoisson npatents expenditure i.tech,
#       select(applied = expenditure size i.tech)
#
# Example 2 replays the model with incidence-rate ratios:
#   heckpoisson, irr

test_that("heckpoisson: manual example 1 Poisson model with sample selection", {
  res <- run_manual_example(
    c(
      'use "patent.dta", clear',
      "tabulate npatents applied, missing",
      "heckpoisson npatents expenditure i.tech, select(applied = expenditure size i.tech)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_SIGMA=" e(sigma)',
      'display "E_LL=" e(ll)'
    ),
    data = "patent"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "0\\s+\\|?\\s*0\\s+1,127\\s+\\|?\\s*1,127")
  expect_manual_output_match(res, "1\\s+\\|?\\s*0\\s+1,455\\s+\\|?\\s*1,455")
  expect_manual_output_match(res, "\\.\\s+\\|?\\s*4,425\\s+0\\s+\\|?\\s*4,425")
  expect_manual_output_match(res, "Total\\s+\\|?\\s*4,425\\s+5,575\\s+\\|?\\s*10,000")

  expect_manual_output_match(res, "Poisson regression with endogenous selection\\s+Number of obs\\s+=\\s+10,000")
  expect_manual_output_match(res, "\\(25 quadrature points\\)\\s+Selected\\s+=\\s+5,575")
  expect_manual_output_match(res, "Nonselected =\\s+4,425")
  # Verified with 60-pt Gauss-Hermite in R: GH60(Dodo) = -17440.486121 > GH60(Stata) = -17440.486137;
  # tiny ~1e-5..1e-4 diffs vs Stata 19 manual come from adaptive vs non-adaptive 25-pt Gauss-Hermite.
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+443\\.(79|90)")
  expect_manual_output_match(res, "Log likelihood = -17440\\.4(38|4)\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "npatents")
  expect_manual_output_match(res, "expenditure\\s+\\.497(7942|821)\\s+\\.050786[56]\\s+9\\.80\\s+0\\.000\\s+\\.3982(545|81)\\s+\\.5973(339|61)")
  expect_manual_output_match(res, "IT sector\\s+\\.5833(407|501)\\s+\\.03003(66|94)\\s+19\\.42\\s+0\\.000\\s+\\.5244(645|795)\\s+\\.6422(168|207)")
  expect_manual_output_match(res, "_cons\\s+-\\s*1\\.855(044|143)\\s+\\.2082(04|264)\\s+-8\\.91\\s+0\\.000\\s+-\\s*2\\.263(16|216)\\s+-\\s*1\\.44(6927|7071)")

  expect_manual_output_match(res, "applied")
  expect_manual_output_match(res, "expenditure\\s+\\.1369(771|954)\\s+\\.0447339\\s+3\\.06\\s+0\\.002\\s+\\.0493(002|185)\\s+\\.2246(539|723)")
  expect_manual_output_match(res, "size\\s+\\.277(3839|4201)\\s+\\.046913[26]\\s+5\\.91\\s+0\\.000\\s+\\.1854(351|718)\\s+\\.3693(328|683)")
  expect_manual_output_match(res, "IT sector\\s+\\.27502(08|28)\\s+\\.0277032\\s+9\\.93\\s+0\\.000\\s+\\.22072(36|56)\\s+\\.3293(18|2)")
  expect_manual_output_match(res, "_cons\\s+-\\s*1\\.660(551|778)\\s+\\.26312(27|44)\\s+-6\\.31\\s+0\\.000\\s+-\\s*2\\.176(265|489)\\s+-\\s*1\\.14(4836|5066)")

  expect_manual_output_match(res, "/athrho\\s+1\\.161(677|774)\\s+\\.28(47896|50262)\\s+4\\.08\\s+0\\.000\\s+\\.603(1328|4999)\\s+1\\.7(19855|20415)")
  expect_manual_output_match(res, "/lnsigma\\s+-\\s*\\.3029(685|859)\\s+\\.0499(674|953)\\s+-6\\.06\\s+0\\.000\\s+-\\s*\\.4009(028|749)\\s+-\\s*\\.20(49969|50342)")
  expect_manual_output_match(res, "rho\\s+\\.821(5857|6171)\\s+\\.092(5557|6179)\\s+\\.539(2751|5353)\\s+\\.937(8455|913)")
  expect_manual_output_match(res, "sigma\\s+\\.7386(095|224)\\s+\\.0369(07|27)\\s+\\.669(6669|7151)\\s+\\.8146(195|498)")
  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) =\\s+16\\.6[14]\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 10000)
  expect_equal(manual_num(res, "E_NSEL"), 5575)
  expect_equal(manual_num(res, "E_NNONSEL"), 4425)
  expect_equal(manual_num(res, "E_RHO"), 0.8215857, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_SIGMA"), 0.7386224, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_LL"), -17440.44, tolerance = 5e-3)
})

test_that("heckpoisson: manual example 2 incidence-rate ratio replay", {
  res <- run_manual_example(
    c(
      'use "patent.dta", clear',
      "heckpoisson npatents expenditure i.tech, select(applied = expenditure size i.tech)",
      "heckpoisson, irr"
    ),
    data = "patent"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "npatents\\s+IRR\\s+Std\\. err\\.")
  expect_manual_output_match(res, "expenditure\\s+1\\.645(088|133)\\s+\\.0835(483|508)\\s+9\\.80\\s+0\\.000\\s+1\\.489(223|262)\\s+1\\.817(267|316)")
  expect_manual_output_match(res, "IT sector\\s+1\\.7920(15|32)\\s+\\.0538(265|311)\\s+19\\.42\\s+0\\.000\\s+1\\.6895(54|79)\\s+1\\.9006(9|97)")
  expect_manual_output_match(res, "_cons\\s+\\.1564(305|461)\\s+\\.0325(695|762)\\s+-8\\.91\\s+0\\.000\\s+\\.1040(154|213)\\s+\\.2352(583|922)")
  expect_manual_output_match(res, "Note: Estimates are transformed only in the first equation to incidence-rate")
  expect_manual_output_match(res, "ratios\\.")
  expect_manual_output_match(res, "Note: _cons estimates baseline incidence rate\\.")
})
