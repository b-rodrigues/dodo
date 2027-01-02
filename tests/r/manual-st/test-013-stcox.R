# Stata 19 Survival Analysis Reference Manual — stcox
# https://www.stata.com/manuals/ststcox.pdf
#
# Worked examples:
# - Example 1: Cox regression with uncensored data + nohr replay (kva.dta)
# - Example 2: Cox regression with censored data + rescaled age (drugtr.dta)
# - Example 3: Time-varying covariates in multiple-record data (stan3.dta)
# - Example 4: Time-varying covariates with tvc()/texp() vs stsplit (drugtr2.dta)
# - Example 5: Time-varying coefficient via tvc(age) (drugtr.dta)
# - Example 6: Robust estimate of variance (stan3.dta)
# - Example 7: Multiple-failure data with vce(robust) and vce(cluster id) (mfail.dta)
# - Example 8: Stratified estimation (stan3.dta)
# - Example 9: Cox regression as Poisson regression via stsplit (drugtr.dta)
# - Example 10: Cox regression with shared frailty (catheter.dta)
#
# Manual quirks noted:
# - Example 2: replacing `age = age/5` promotes age from byte to float and
#   changes the displayed log likelihood from -83.323546 to -83.323544.
# - Example 9: after `stsplit, at(failures) riskset(interval)` (582 obs across
#   21 failure times), `poisson _d ibn.interval drug age50, ...` drops the 9
#   observations with missing interval (after t=33), giving Number of obs = 573.

test_that("ST manual 013 stcox: Example 1 uncensored data and nohr replay (kva.dta)", {
  res <- run_manual_example(
    c(
      'use "kva.dta", clear',
      'list',
      'stset failtime',
      'display "EX1_BEGIN"',
      'stcox load bearings',
      'display "EX1_NOHR_BEGIN"',
      'stcox, nohr'
    ),
    data = "kva"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX1_NOHR_BEGIN")
  expect_manual_output_match(ex1, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(ex1, "No\\. of subjects\\s*=", 12, tol = 0, label = "ex1 subjects")
  expect_manual_row_approx(ex1, "Number of obs\\s*=", 12, tol = 0, label = "ex1 N")
  expect_manual_row_approx(ex1, "No\\. of failures\\s*=", 12, tol = 0, label = "ex1 failures")
  expect_manual_row_approx(ex1, "Time at risk\\s*=", 896, tol = 0, label = "ex1 risk")
  expect_manual_row_approx(ex1, "LR chi2\\(2\\)\\s*=", 23.39, tol = 0.02, label = "ex1 LR chi2")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -8.577853, tol = 1e-4, label = "ex1 ll")
  expect_manual_row_approx(ex1, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "ex1 p")
  expect_manual_row_approx(ex1, "^\\s*load\\s+", c(1.52647, 0.2188172, 2.95, 0.003, 1.152576, 2.021653), tol = 1e-3, label = "ex1 load HR")
  expect_manual_row_approx(ex1, "^\\s*bearings\\s+", c(0.0636433, 0.0746609, -2.35, 0.019, 0.0063855, 0.6343223), tol = 1e-3, label = "ex1 bearings HR")

  nohr <- manual_section(res, "EX1_NOHR_BEGIN")
  expect_manual_output_match(nohr, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(nohr, "LR chi2\\(2\\)\\s*=", 23.39, tol = 0.02, label = "nohr LR chi2")
  expect_manual_row_approx(nohr, "Log likelihood\\s*=", -8.577853, tol = 1e-4, label = "nohr ll")
  expect_manual_row_approx(nohr, "^\\s*load\\s+", c(0.4229578, 0.1433485, 2.95, 0.003, 0.1419999, 0.7039157), tol = 1e-3, label = "nohr load")
  expect_manual_row_approx(nohr, "^\\s*bearings\\s+", c(-2.754461, 1.173115, -2.35, 0.019, -5.053723, -0.4551981), tol = 1e-3, label = "nohr bearings")
})

test_that("ST manual 013 stcox: Example 2 censored data and rescaled age (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "EX2_ST_BEGIN"',
      'st',
      'summarize',
      'display "EX2_FIT1_BEGIN"',
      'stcox drug age',
      'replace age = age/5',
      'display "EX2_FIT2_BEGIN"',
      'stcox drug age, nolog'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  st_sec <- manual_section(res, "EX2_ST_BEGIN", "EX2_FIT1_BEGIN")
  expect_manual_output_match(st_sec, "-> stset studytime, failure\\(died\\)")
  expect_manual_row_approx(st_sec, "^\\s*studytime\\s+", c(48, 15.5, 10.25629, 1, 39), tol = 1e-3, label = "ex2 sum studytime")
  expect_manual_row_approx(st_sec, "^\\s*died\\s+", c(48, 0.6458333, 0.4833211, 0, 1), tol = 1e-3, label = "ex2 sum died")
  expect_manual_row_approx(st_sec, "^\\s*drug\\s+", c(48, 0.5833333, 0.4982238, 0, 1), tol = 1e-3, label = "ex2 sum drug")
  expect_manual_row_approx(st_sec, "^\\s*age\\s+", c(48, 55.875, 5.659205, 47, 67), tol = 1e-3, label = "ex2 sum age")

  fit1 <- manual_section(res, "EX2_FIT1_BEGIN", "EX2_FIT2_BEGIN")
  expect_manual_row_approx(fit1, "No\\. of subjects\\s*=", 48, tol = 0, label = "fit1 subjects")
  expect_manual_row_approx(fit1, "Number of obs\\s*=", 48, tol = 0, label = "fit1 N")
  expect_manual_row_approx(fit1, "No\\. of failures\\s*=", 31, tol = 0, label = "fit1 failures")
  expect_manual_row_approx(fit1, "Time at risk\\s*=", 744, tol = 0, label = "fit1 risk")
  expect_manual_row_approx(fit1, "LR chi2\\(2\\)\\s*=", 33.18, tol = 0.02, label = "fit1 LR chi2")
  expect_manual_row_approx(fit1, "Log likelihood\\s*=", -83.323546, tol = 1e-4, label = "fit1 ll")
  expect_manual_row_approx(fit1, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "fit1 p")
  expect_manual_row_approx(fit1, "^\\s*drug\\s+", c(0.1048772, 0.0477017, -4.96, 0.000, 0.0430057, 0.2557622), tol = 1e-3, label = "fit1 drug")
  expect_manual_row_approx(fit1, "^\\s*age\\s+", c(1.120325, 0.0417711, 3.05, 0.002, 1.041375, 1.20526), tol = 1e-3, label = "fit1 age")

  fit2 <- manual_section(res, "EX2_FIT2_BEGIN")
  expect_manual_row_approx(fit2, "LR chi2\\(2\\)\\s*=", 33.18, tol = 0.02, label = "fit2 LR chi2")
  expect_manual_row_approx(fit2, "Log likelihood\\s*=", -83.323544, tol = 1e-4, label = "fit2 ll")
  expect_manual_row_approx(fit2, "^\\s*drug\\s+", c(0.1048772, 0.0477017, -4.96, 0.000, 0.0430057, 0.2557622), tol = 1e-3, label = "fit2 drug")
  expect_manual_row_approx(fit2, "^\\s*age\\s+", c(1.764898, 0.3290196, 3.05, 0.002, 1.224715, 2.543338), tol = 1e-3, label = "fit2 age/5")
})

test_that("ST manual 013 stcox: Example 3 time-varying covariates in multiple-record data (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset t1, failure(died) id(id)',
      'display "EX3_BEGIN"',
      'stcox age posttran surg year'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(ex3, "No\\. of subjects\\s*=", 103, tol = 0, label = "ex3 subjects")
  expect_manual_row_approx(ex3, "Number of obs\\s*=", 172, tol = 0, label = "ex3 N")
  expect_manual_row_approx(ex3, "No\\. of failures\\s*=", 75, tol = 0, label = "ex3 failures")
  expect_manual_row_approx(ex3, "Time at risk\\s*=", 31938.1, tol = 0.2, label = "ex3 risk")
  expect_manual_row_approx(ex3, "LR chi2\\(4\\)\\s*=", 17.56, tol = 0.02, label = "ex3 LR chi2")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -289.53378, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.0015, tol = 1e-3, label = "ex3 p")
  expect_manual_row_approx(ex3, "^\\s*age\\s+", c(1.030224, 0.0143201, 2.14, 0.032, 1.002536, 1.058677), tol = 1e-3, label = "ex3 age")
  expect_manual_row_approx(ex3, "^\\s*posttran\\s+", c(0.9787243, 0.3032597, -0.07, 0.945, 0.5332291, 1.796416), tol = 1e-3, label = "ex3 posttran")
  expect_manual_row_approx(ex3, "^\\s*surgery\\s+", c(0.3738278, 0.163204, -2.25, 0.024, 0.1588759, 0.8796), tol = 1e-3, label = "ex3 surgery")
  expect_manual_row_approx(ex3, "^\\s*year\\s+", c(0.8873107, 0.059808, -1.77, 0.076, 0.7775022, 1.012628), tol = 1e-3, label = "ex3 year")
})

test_that("ST manual 013 stcox: Example 4 tvc() and texp() vs stsplit (drugtr2.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr2.dta", clear',
      'list age drug1 drug2 time cured in 1/12, separator(0)',
      'display "EX4_STSET_BEGIN"',
      'stset time, failure(cured)',
      'display "EX4_BASE_BEGIN"',
      'stcox age drug1 drug2',
      'display "EX4_TVC_BEGIN"',
      'stcox age, tvc(drug1 drug2) texp(exp(-0.35*_t)) nolog',
      'display "EX4_SPLIT_BEGIN"',
      'generate id=_n',
      'streset, id(id)',
      'stsplit, at(failures)',
      'generate drug1emt = drug1*exp(-0.35*_t)',
      'generate drug2emt = drug2*exp(-0.35*_t)',
      'stcox age drug1emt drug2emt'
    ),
    data = "drugtr2"
  )

  expect_identical(res$status, 0L, info = res$output)

  stset_sec <- manual_section(res, "EX4_STSET_BEGIN", "EX4_BASE_BEGIN")
  expect_manual_output_match(stset_sec, "^\\s*45\\s+total observations")
  expect_manual_output_match(stset_sec, "36\\s+failures in single-record/single-failure data")
  expect_manual_output_match(stset_sec, "677\\.9\\s+total analysis time at risk")

  base <- manual_section(res, "EX4_BASE_BEGIN", "EX4_TVC_BEGIN")
  expect_manual_row_approx(base, "No\\. of subjects\\s*=", 45, tol = 0, label = "ex4 base subjects")
  expect_manual_row_approx(base, "No\\. of failures\\s*=", 36, tol = 0, label = "ex4 base failures")
  expect_manual_row_approx(base, "Time at risk\\s*=", 677.9, tol = 0.1, label = "ex4 base risk")
  expect_manual_row_approx(base, "LR chi2\\(3\\)\\s*=", 29.24, tol = 0.02, label = "ex4 base LR chi2")
  expect_manual_row_approx(base, "Log likelihood\\s*=", -101.92504, tol = 1e-3, label = "ex4 base ll")
  expect_manual_row_approx(base, "^\\s*age\\s+", c(0.8759449, 0.0253259, -4.58, 0.000, 0.8276873, 0.9270162), tol = 1e-3, label = "ex4 base age")
  expect_manual_row_approx(base, "^\\s*drug1\\s+", c(1.008482, 0.0043249, 1.97, 0.049, 1.000041, 1.016994), tol = 1e-3, label = "ex4 base drug1")
  expect_manual_row_approx(base, "^\\s*drug2\\s+", c(1.00189, 0.0047971, 0.39, 0.693, 0.9925323, 1.011337), tol = 1e-3, label = "ex4 base drug2")

  tvc <- manual_section(res, "EX4_TVC_BEGIN", "EX4_SPLIT_BEGIN")
  expect_manual_row_approx(tvc, "LR chi2\\(3\\)\\s*=", 36.98, tol = 0.02, label = "ex4 tvc LR chi2")
  expect_manual_row_approx(tvc, "Log likelihood\\s*=", -98.052763, tol = 1e-3, label = "ex4 tvc ll")
  expect_manual_row_approx(tvc, "^\\s*age\\s+", c(0.8614636, 0.028558, -4.50, 0.000, 0.8072706, 0.9192948), tol = 1e-3, label = "ex4 tvc age")
  expect_manual_row_approx(tvc, "^\\s*drug1\\s+", c(1.304744, 0.1135967, 3.06, 0.002, 1.100059, 1.547514), tol = 1e-3, label = "ex4 tvc drug1")
  expect_manual_row_approx(tvc, "^\\s*drug2\\s+", c(1.200613, 0.1113218, 1.97, 0.049, 1.001103, 1.439882), tol = 1e-3, label = "ex4 tvc drug2")
  expect_manual_output_match(tvc, "Note: Variables in tvc equation interacted with exp\\(-0\\.35\\*_t\\)\\.")

  spl <- manual_section(res, "EX4_SPLIT_BEGIN")
  expect_manual_output_match(spl, "\\(31 failure times\\)")
  expect_manual_output_match(spl, "\\(812 observations \\(episodes\\) created\\)")
  expect_manual_row_approx(spl, "No\\. of subjects\\s*=", 45, tol = 0, label = "ex4 split subjects")
  expect_manual_row_approx(spl, "Number of obs\\s*=", 857, tol = 0, label = "ex4 split N")
  expect_manual_row_approx(spl, "No\\. of failures\\s*=", 36, tol = 0, label = "ex4 split failures")
  expect_manual_row_approx(spl, "LR chi2\\(3\\)\\s*=", 36.98, tol = 0.02, label = "ex4 split LR chi2")
  expect_manual_row_approx(spl, "Log likelihood\\s*=", -98.052763, tol = 1e-3, label = "ex4 split ll")
  expect_manual_row_approx(spl, "^\\s*age\\s+", c(0.8614636, 0.028558, -4.50, 0.000, 0.8072706, 0.9192948), tol = 1e-3, label = "ex4 split age")
  expect_manual_row_approx(spl, "^\\s*drug1emt\\s+", c(1.304744, 0.1135967, 3.06, 0.002, 1.100059, 1.547514), tol = 1e-3, label = "ex4 split drug1emt")
  expect_manual_row_approx(spl, "^\\s*drug2emt\\s+", c(1.200613, 0.1113218, 1.97, 0.049, 1.001103, 1.439882), tol = 1e-3, label = "ex4 split drug2emt")
})

test_that("ST manual 013 stcox: Example 5 time-varying coefficient tvc(age) (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "EX5_BEGIN"',
      'stcox drug age, tvc(age)'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex5 <- manual_section(res, "EX5_BEGIN")
  expect_manual_row_approx(ex5, "No\\. of subjects\\s*=", 48, tol = 0, label = "ex5 subjects")
  expect_manual_row_approx(ex5, "No\\. of failures\\s*=", 31, tol = 0, label = "ex5 failures")
  expect_manual_row_approx(ex5, "Time at risk\\s*=", 744, tol = 0, label = "ex5 risk")
  expect_manual_row_approx(ex5, "LR chi2\\(3\\)\\s*=", 33.63, tol = 0.02, label = "ex5 LR chi2")
  expect_manual_row_approx(ex5, "Log likelihood\\s*=", -83.095036, tol = 1e-3, label = "ex5 ll")
  expect_manual_row_approx(ex5, "^\\s*drug\\s+", c(0.1059862, 0.0478178, -4.97, 0.000, 0.0437737, 0.2566171), tol = 1e-3, label = "ex5 main drug")
  expect_manual_row_approx(ex5, "^\\s*age\\s+", c(1.156977, 0.07018, 2.40, 0.016, 1.027288, 1.303037), occurrence = 1L, tol = 1e-3, label = "ex5 main age")
  expect_manual_row_approx(ex5, "^\\s*age\\s+", c(0.9970966, 0.0042415, -0.68, 0.494, 0.988818, 1.005445), occurrence = 2L, tol = 1e-3, label = "ex5 tvc age")
  expect_manual_output_match(ex5, "Note: Variables in tvc equation interacted with _t\\.")
})

test_that("ST manual 013 stcox: Example 6 robust variance estimator (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset t1, failure(died) id(id)',
      'display "EX6_BEGIN"',
      'stcox age posttran surg year, vce(robust)'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6 <- manual_section(res, "EX6_BEGIN")
  expect_manual_row_approx(ex6, "No\\. of subjects\\s*=", 103, tol = 0, label = "ex6 subjects")
  expect_manual_row_approx(ex6, "Number of obs\\s*=", 172, tol = 0, label = "ex6 N")
  expect_manual_row_approx(ex6, "No\\. of failures\\s*=", 75, tol = 0, label = "ex6 failures")
  expect_manual_row_approx(ex6, "Time at risk\\s*=", 31938.1, tol = 0.2, label = "ex6 risk")
  expect_manual_row_approx(ex6, "Wald chi2\\(4\\)\\s*=", 19.68, tol = 0.05, label = "ex6 Wald")
  expect_manual_row_approx(ex6, "Log pseudolikelihood\\s*=", -289.53378, tol = 1e-3, label = "ex6 ll")
  expect_manual_row_approx(ex6, "Prob > chi2\\s*=", 0.0006, tol = 1e-3, label = "ex6 p")
  expect_manual_output_match(ex6, "Std\\. err\\. adjusted for 103 clusters in id")
  expect_manual_row_approx(ex6, "^\\s*age\\s+", c(1.030224, 0.0148771, 2.06, 0.039, 1.001474, 1.059799), tol = 1e-3, label = "ex6 age")
  expect_manual_row_approx(ex6, "^\\s*posttran\\s+", c(0.9787243, 0.2961736, -0.07, 0.943, 0.5408498, 1.771104), tol = 1e-3, label = "ex6 posttran")
  expect_manual_row_approx(ex6, "^\\s*surgery\\s+", c(0.3738278, 0.1304912, -2.82, 0.005, 0.1886013, 0.7409665), tol = 1e-3, label = "ex6 surgery")
  expect_manual_row_approx(ex6, "^\\s*year\\s+", c(0.8873107, 0.0613176, -1.73, 0.084, 0.7749139, 1.01601), tol = 1e-3, label = "ex6 year")
})

test_that("ST manual 013 stcox: Example 7 multiple-failure data and clustering (mfail.dta)", {
  res <- run_manual_example(
    c(
      'use "mfail.dta", clear',
      'display "EX7_DESC_BEGIN"',
      'stdescribe',
      'display "EX7_FIT1_BEGIN"',
      'stcox x1 x2, vce(robust)',
      'display "EX7_RESET_BEGIN"',
      'stgen nf = nfailures()',
      'egen newid = group(id nf)',
      'sort newid t',
      'by newid: replace t = t - t0[1]',
      'by newid: gen newt0 = t0 - t0[1]',
      'stset t, id(newid) failure(d) time0(newt0) noshow',
      'display "EX7_FIT2_BEGIN"',
      'stcox x1 x2, vce(robust) nolog',
      'display "EX7_FIT3_BEGIN"',
      'stcox x1 x2, vce(cluster id) nolog'
    ),
    data = "mfail"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "EX7_DESC_BEGIN", "EX7_FIT1_BEGIN")
  expect_manual_row_approx(desc, "Number of subjects\\s+", 926, tol = 0, label = "ex7 desc subj")
  expect_manual_row_approx(desc, "Number of records\\s+", c(1734, 1.87257, 1, 2, 4), tol = 1e-3, label = "ex7 desc rec")
  expect_manual_row_approx(desc, "Time at risk\\s+", c(435855, 470.6857, 1, 477, 960), tol = 1e-2, label = "ex7 desc risk")
  expect_manual_row_approx(desc, "Failures\\s+", c(808, 0.8725702, 0, 1, 3), tol = 1e-3, label = "ex7 desc fail")

  fit1 <- manual_section(res, "EX7_FIT1_BEGIN", "EX7_RESET_BEGIN")
  expect_manual_row_approx(fit1, "No\\. of subjects\\s*=", 926, tol = 0, label = "ex7 fit1 subj")
  expect_manual_row_approx(fit1, "Number of obs\\s*=", 1734, tol = 0, label = "ex7 fit1 N")
  expect_manual_row_approx(fit1, "No\\. of failures\\s*=", 808, tol = 0, label = "ex7 fit1 fail")
  expect_manual_row_approx(fit1, "Time at risk\\s*=", 435855, tol = 0.5, label = "ex7 fit1 risk")
  expect_manual_row_approx(fit1, "Wald chi2\\(2\\)\\s*=", 152.13, tol = 0.1, label = "ex7 fit1 Wald")
  expect_manual_row_approx(fit1, "Log pseudolikelihood\\s*=", -4978.1914, tol = 1e-2, label = "ex7 fit1 ll")
  expect_manual_output_match(fit1, "Std\\. err\\. adjusted for 926 clusters in id")
  expect_manual_row_approx(fit1, "^\\s*x1\\s+", c(2.273456, 0.1868211, 9.99, 0.000, 1.935259, 2.670755), tol = 1e-3, label = "ex7 fit1 x1")
  expect_manual_row_approx(fit1, "^\\s*x2\\s+", c(0.329011, 0.0523425, -6.99, 0.000, 0.2408754, 0.4493951), tol = 1e-3, label = "ex7 fit1 x2")

  rst <- manual_section(res, "EX7_RESET_BEGIN", "EX7_FIT2_BEGIN")
  expect_manual_output_match(rst, "1,734\\s+subjects")
  expect_manual_output_match(rst, "808\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(rst, "435,444\\s+total analysis time at risk")

  fit2 <- manual_section(res, "EX7_FIT2_BEGIN", "EX7_FIT3_BEGIN")
  expect_manual_row_approx(fit2, "No\\. of subjects\\s*=", 1734, tol = 0, label = "ex7 fit2 subj")
  expect_manual_row_approx(fit2, "Time at risk\\s*=", 435444, tol = 0.5, label = "ex7 fit2 risk")
  expect_manual_row_approx(fit2, "Wald chi2\\(2\\)\\s*=", 88.51, tol = 0.1, label = "ex7 fit2 Wald")
  expect_manual_row_approx(fit2, "Log pseudolikelihood\\s*=", -5062.5815, tol = 1e-2, label = "ex7 fit2 ll")
  expect_manual_output_match(fit2, "Std\\. err\\. adjusted for 1,734 clusters in newid")
  expect_manual_row_approx(fit2, "^\\s*x1\\s+", c(2.002547, 0.1936906, 7.18, 0.000, 1.656733, 2.420542), tol = 1e-3, label = "ex7 fit2 x1")
  expect_manual_row_approx(fit2, "^\\s*x2\\s+", c(0.2946263, 0.0569167, -6.33, 0.000, 0.2017595, 0.4302382), tol = 1e-3, label = "ex7 fit2 x2")

  fit3 <- manual_section(res, "EX7_FIT3_BEGIN")
  expect_manual_row_approx(fit3, "Wald chi2\\(2\\)\\s*=", 93.66, tol = 0.1, label = "ex7 fit3 Wald")
  expect_manual_row_approx(fit3, "Log pseudolikelihood\\s*=", -5062.5815, tol = 1e-2, label = "ex7 fit3 ll")
  expect_manual_output_match(fit3, "Std\\. err\\. adjusted for 926 clusters in id")
  expect_manual_row_approx(fit3, "^\\s*x1\\s+", c(2.002547, 0.1920151, 7.24, 0.000, 1.659452, 2.416576), tol = 1e-3, label = "ex7 fit3 x1")
  expect_manual_row_approx(fit3, "^\\s*x2\\s+", c(0.2946263, 0.0544625, -6.61, 0.000, 0.2050806, 0.4232709), tol = 1e-3, label = "ex7 fit3 x2")
})

test_that("ST manual 013 stcox: Example 8 stratified estimation (stan3.dta)", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'generate pgroup = year',
      'recode pgroup min/69=1 70/72=2 73/max=3',
      'display "EX8_BEGIN"',
      'stcox age posttran surg year, strata(pgroup) nolog'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex8 <- manual_section(res, "EX8_BEGIN")
  expect_manual_output_match(ex8, "Stratified Cox regression with Breslow method for ties")
  expect_manual_output_match(ex8, "Strata variable: pgroup")
  expect_manual_row_approx(ex8, "No\\. of subjects\\s*=", 103, tol = 0, label = "ex8 subj")
  expect_manual_row_approx(ex8, "Number of obs\\s*=", 172, tol = 0, label = "ex8 N")
  expect_manual_row_approx(ex8, "No\\. of failures\\s*=", 75, tol = 0, label = "ex8 fail")
  expect_manual_row_approx(ex8, "Time at risk\\s*=", 31938.1, tol = 0.2, label = "ex8 risk")
  expect_manual_row_approx(ex8, "LR chi2\\(4\\)\\s*=", 20.67, tol = 0.05, label = "ex8 LR chi2")
  expect_manual_row_approx(ex8, "Log likelihood\\s*=", -213.35033, tol = 1e-3, label = "ex8 ll")
  expect_manual_row_approx(ex8, "Prob > chi2\\s*=", 0.0004, tol = 1e-3, label = "ex8 p")
  expect_manual_row_approx(ex8, "^\\s*age\\s+", c(1.027406, 0.0150188, 1.85, 0.064, 0.9983874, 1.057268), tol = 1e-3, label = "ex8 age")
  expect_manual_row_approx(ex8, "^\\s*posttran\\s+", c(1.075476, 0.3354669, 0.23, 0.816, 0.583567, 1.982034), tol = 1e-3, label = "ex8 posttran")
  expect_manual_row_approx(ex8, "^\\s*surgery\\s+", c(0.2222415, 0.1218386, -2.74, 0.006, 0.0758882, 0.6508429), tol = 1e-3, label = "ex8 surgery")
  expect_manual_row_approx(ex8, "^\\s*year\\s+", c(0.5523966, 0.1132688, -2.89, 0.004, 0.3695832, 0.825638), tol = 1e-3, label = "ex8 year")
})

test_that("ST manual 013 stcox: Example 9 Cox regression as Poisson regression (drugtr.dta)", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'generate age50 = age - 50',
      'display "EX9_COX_BEGIN"',
      'stcox drug age50',
      'generate id = _n',
      'streset, id(id)',
      'display "EX9_SPLIT_BEGIN"',
      'stsplit, at(failures) riskset(interval)',
      'gsort _t -_d',
      'by _t: generate tolist = (_n==1) & _d',
      'list _t0 _t interval if tolist',
      'generate time_exposed = _t - _t0',
      'display "EX9_POISSON_BEGIN"',
      'poisson _d ibn.interval drug age50, exposure(time_exposed) noconstant irr'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  cox <- manual_section(res, "EX9_COX_BEGIN", "EX9_SPLIT_BEGIN")
  expect_manual_row_approx(cox, "LR chi2\\(2\\)\\s*=", 33.18, tol = 0.02, label = "ex9 cox LR chi2")
  expect_manual_row_approx(cox, "Log likelihood\\s*=", -83.323546, tol = 1e-4, label = "ex9 cox ll")
  expect_manual_row_approx(cox, "^\\s*drug\\s+", c(0.1048772, 0.0477017, -4.96, 0.000, 0.0430057, 0.2557622), tol = 1e-3, label = "ex9 cox drug")
  expect_manual_row_approx(cox, "^\\s*age50\\s+", c(1.120325, 0.0417711, 3.05, 0.002, 1.041375, 1.20526), tol = 1e-3, label = "ex9 cox age50")

  spl <- manual_section(res, "EX9_SPLIT_BEGIN", "EX9_POISSON_BEGIN")
  expect_manual_output_match(spl, "\\(21 failure times\\)")
  expect_manual_output_match(spl, "\\(534 observations \\(episodes\\) created\\)")
  expect_manual_row_approx(spl, "^\\s*1\\.\\s+", c(0, 1, 1), tol = 0, label = "ex9 interval 1")
  expect_manual_row_approx(spl, "^\\s*517\\.\\s+", c(17, 22, 16), tol = 0, label = "ex9 interval 16")
  expect_manual_row_approx(spl, "^\\s*576\\.\\s+", c(28, 33, 21), tol = 0, label = "ex9 interval 21")

  poi <- manual_section(res, "EX9_POISSON_BEGIN")
  expect_manual_output_match(poi, "Poisson regression")
  expect_manual_row_approx(poi, "Number of obs\\s*=", 573, tol = 0, label = "ex9 poi N")
  expect_manual_row_approx(poi, "Wald chi2\\(23\\)\\s*=", 224.18, tol = 0.2, label = "ex9 poi Wald")
  expect_manual_row_approx(poi, "Log likelihood\\s*=", -99.937354, tol = 1e-3, label = "ex9 poi ll")
  expect_manual_row_approx(poi, "^\\s*1\\s+", c(0.0360771, 0.0284092, -4.22, 0.000, 0.0077081, 0.1688562), tol = 1e-3, label = "ex9 poi int 1")
  expect_manual_row_approx(poi, "^\\s*2\\s+", c(0.0215286, 0.0225926, -3.66, 0.000, 0.0027526, 0.1683778), tol = 1e-3, label = "ex9 poi int 2")
  expect_manual_row_approx(poi, "^\\s*8\\s+", c(0.1203377, 0.0744625, -3.42, 0.001, 0.0357845, 0.4046762), tol = 1e-3, label = "ex9 poi int 8")
  expect_manual_row_approx(poi, "^\\s*16\\s+", c(0.0670895, 0.0503478, -3.60, 0.000, 0.0154122, 0.2920415), tol = 1e-3, label = "ex9 poi int 16")
  expect_manual_row_approx(poi, "^\\s*17\\s+", c(0.5736017, 0.4415411, -0.72, 0.470, 0.1268766, 2.59322), tol = 1e-3, label = "ex9 poi int 17")
  expect_manual_row_approx(poi, "^\\s*21\\s+", c(0.2101074, 0.2344194, -1.40, 0.162, 0.0235909, 1.871275), tol = 1e-3, label = "ex9 poi int 21")
  expect_manual_row_approx(poi, "^\\s*drug\\s+", c(0.1048772, 0.0477017, -4.96, 0.000, 0.0430057, 0.2557622), tol = 1e-3, label = "ex9 poi drug")
  expect_manual_row_approx(poi, "^\\s*age50\\s+", c(1.120325, 0.0417711, 3.05, 0.002, 1.041375, 1.20526), tol = 1e-3, label = "ex9 poi age50")
})

test_that("ST manual 013 stcox: Example 10 shared frailty (catheter.dta)", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, fail(infect)',
      'display "EX10_BEGIN"',
      'stcox age female, shared(patient)'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex10 <- manual_section(res, "EX10_BEGIN")
  expect_manual_output_match(ex10, "Gamma shared frailty")
  expect_manual_output_match(ex10, "Group variable: patient")
  expect_manual_row_approx(ex10, "Number of obs\\s*=", 76, tol = 0, label = "ex10 N")
  expect_manual_row_approx(ex10, "Number of groups\\s*=", 38, tol = 0, label = "ex10 groups")
  expect_manual_row_approx(ex10, "No\\. of subjects\\s*=", 76, tol = 0, label = "ex10 subj")
  expect_manual_row_approx(ex10, "No\\. of failures\\s*=", 58, tol = 0, label = "ex10 fail")
  expect_manual_row_approx(ex10, "Time at risk\\s*=", 7424, tol = 0.5, label = "ex10 risk")
  expect_manual_row_approx(ex10, "Wald chi2\\(2\\)\\s*=", 11.66, tol = 0.05, label = "ex10 Wald")
  expect_manual_row_approx(ex10, "Log likelihood\\s*=", -181.97453, tol = 1e-2, label = "ex10 ll")
  expect_manual_row_approx(ex10, "Prob > chi2\\s*=", 0.0029, tol = 1e-3, label = "ex10 p")
  expect_manual_row_approx(ex10, "^\\s*age\\s+", c(1.006202, 0.0120965, 0.51, 0.607, 0.9827701, 1.030192), tol = 1e-3, label = "ex10 age")
  expect_manual_row_approx(ex10, "^\\s*female\\s+", c(0.2068678, 0.095708, -3.41, 0.001, 0.0835376, 0.5122756), tol = 1e-3, label = "ex10 female")
  expect_manual_row_approx(ex10, "^\\s*theta\\s+", c(0.4754497, 0.2673108), tol = 2e-3, label = "ex10 theta")
  expect_manual_row_approx(ex10, "chibar2\\(01\\)\\s*=", 6.27, tol = 0.05, label = "ex10 chibar2")
  expect_manual_row_approx(ex10, "Prob >= chibar2\\s*=", 0.006, tol = 2e-3, label = "ex10 p chibar2")
})
