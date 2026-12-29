# Stata 19 Adaptive Designs Reference Manual — gs (introduction to gs commands)
# https://www.stata.com/manuals/adaptgs.pdf
#
# Examples 1-12 in Remarks and examples: gsbounds (Pocock,
# O'Brien-Fleming, futility, one-sided Kim-DeMets, uneven looks), gsdesign
# method examples (onemean, oneproportion, twomeans, twoproportions,
# logrank), and user-defined myztest.

gs_bounds_script <- function(command, prefix, extra = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_EFFPARAM=" %%16.12g r(effparam)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    extra
  )
}

gs_design_script <- function(command, prefix, extra = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_EFFPARAM=" %%16.12g r(effparam)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    extra
  )
}

test_that("gs: example 1 two-sided Pocock efficacy bounds for three looks", {
  res <- run_manual_example(gs_bounds_script(
    "gsbounds, alpha(0.05) power(0.9) efficacy(pocock) nlooks(3)", "E1"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1506")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "-2.2895", "2.2895", "0.0221")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "-2.2895", "2.2895", "0.0221")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "-2.2895", "2.2895", "0.0221")))
  expect_equal(manual_num(res, "E1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1_POWER"), 0.9)
  expect_equal(manual_num(res, "E1_BETA"), 0.1)
  expect_equal(manual_num(res, "E1_NLOOKS"), 3)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.1506, tolerance = 5e-4)
})

test_that("gs: example 2 two-sided O'Brien-Fleming efficacy bounds", {
  res <- run_manual_example(gs_bounds_script(
    "gsbounds, alpha(0.05) power(0.9) efficacy(obfleming) nlooks(3)", "E2"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0161")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "-3.4711", "3.4711", "0.0005")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "-2.4544", "2.4544", "0.0141")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "-2.0040", "2.0040", "0.0451")))
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0161, tolerance = 5e-4)
})

test_that("gs: example 3 O'Brien-Fleming efficacy and nonbinding Pocock futility", {
  res <- run_manual_example(gs_bounds_script(
    "gsbounds, alpha(0.05) power(0.9) efficacy(obfleming) futility(pocock) nlooks(3)",
    "E3"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*Pocock,\\s*nonbinding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2601")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "-3.4711", "3.4711", "0.0005", "-0.4661", "0.4661", "0.6411")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "-2.4544", "2.4544", "0.0141", "-1.3363", "1.3363", "0.1814")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "-2.0040", "2.0040", "0.0451", "-2.0040", "2.0040", "0.0451")))
  expect_equal(manual_num(res, "E3_STOP"), 2)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_identical(manual_tag(res, "E3_FUTBND"), "pocock")
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.2601, tolerance = 5e-4)
})

test_that("gs: example 4 one-sided upper Kim-DeMets efficacy and binding futility", {
  res <- run_manual_example(gs_bounds_script(
    "gsbounds, alpha(0.025) power(0.9) efficacy(kdemets(3)) futility(kdemets(3), binding) nlooks(3) onesided",
    "E4"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Kim.*DeMets,\\s*binding,\\s*rho = 3\\.0000")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0308")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "3.1130", "0.0009", "-0.7779", "0.7817")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "2.4619", "0.0069", "0.7788", "0.2180")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "1.9920", "0.0232", "1.9920", "0.0232")))
  expect_equal(manual_num(res, "E4_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E4_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E4_BINDING"), 1)
  expect_equal(manual_num(res, "E4_STOP"), 2)
  expect_identical(manual_tag(res, "E4_EFFBND"), "kdemets")
  expect_identical(manual_tag(res, "E4_FUTBND"), "kdemets")
  expect_equal(manual_num(res, "E4_EFFPARAM"), 3)
  expect_equal(manual_num(res, "E4_FUTPARAM"), 3)
  expect_equal(manual_num(res, "E4_INFO_RATIO"), 1.0308, tolerance = 5e-4)
})

test_that("gs: example 5 graphbounds for the one-sided binding futility design", {
  res <- run_manual_example(c(
    "gsbounds, alpha(0.025) power(0.9) efficacy(kdemets(3)) futility(kdemets(3), binding) nlooks(3) onesided graphbounds",
    'graph export "bounds.svg", replace'
  ), allow_gui_noop = FALSE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending Kim.*DeMets")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0308")
  expect_manual_plot_saved(res, "bounds.svg")
})

test_that("gs: example 6 unevenly spaced looks with efficacy and nonbinding futility", {
  res <- run_manual_example(gs_bounds_script(
    "gsbounds, alpha(0.05) power(0.9) efficacy(obfleming) futility(wtsiatis(0.25)) information(0.25 0.5 0.65 0.75 0.84 0.92 1) graphbounds(xdimlooks)",
    "E6"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*Wang.*Tsiatis,\\s*nonbinding,\\s*Delta = 0\\.2500")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2409")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.25", "-4.1845", "4.1845", "0.0000", ".", ".", ".")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.50", "-2.9589", "2.9589", "0.0031", "-0.7473", "0.7473", "0.4549")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.65", "-2.5951", "2.5951", "0.0095", "-1.2198", "1.2198", "0.2225")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.75", "-2.4159", "2.4159", "0.0157", "-1.4952", "1.4952", "0.1349")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("0.84", "-2.2828", "2.2828", "0.0224", "-1.7231", "1.7231", "0.0849")))
  expect_manual_output_match(res, manual_gs_row_regex(6, c("0.92", "-2.1813", "2.1813", "0.0292", "-1.9128", "1.9128", "0.0558")))
  expect_manual_output_match(res, manual_gs_row_regex(7, c("1.00", "-2.0923", "2.0923", "0.0364", "-2.0923", "2.0923", "0.0364")))
  expect_equal(manual_num(res, "E6_NLOOKS"), 7)
  expect_equal(manual_num(res, "E6_STOP"), 2)
  expect_identical(manual_tag(res, "E6_FUTBND"), "wtsiatis")
  expect_equal(manual_num(res, "E6_FUTPARAM"), 0.25)
  expect_equal(manual_num(res, "E6_INFO_RATIO"), 1.2409, tolerance = 5e-4)
})

test_that("gs: example 7 one-sample mean design", {
  res <- run_manual_example(gs_design_script(
    "gsdesign onemean 0 0.5, sd(2) alpha(0.025) power(0.9) efficacy(obfleming) nlooks(2) onesided",
    "E7"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample mean test")
  expect_manual_output_match(res, "\\bt test\\b")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.2500")
  expect_manual_output_match(res, "H0\\s*=\\s*171\\.78")
  expect_manual_output_match(res, "Ha\\s*=\\s*145\\.20")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0071")
  expect_manual_output_match(res, "N fixed\\s*=\\s*171")
  expect_manual_output_match(res, "N max\\s*=\\s*172")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "2.7965", "0.0026", "86")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "1.9774", "0.0240", "172")))
  expect_identical(manual_tag(res, "E7_METHOD"), "onemean")
  expect_equal(manual_num(res, "E7_ESS0"), 171.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E7_ESS1"), 145.20, tolerance = 0.01)
  expect_equal(manual_num(res, "E7_N_FIXED"), 171)
  expect_equal(manual_num(res, "E7_N_MAX"), 172)
  expect_equal(manual_num(res, "E7_INFO_RATIO"), 1.0071, tolerance = 5e-4)
})

test_that("gs: example 8 one-sample proportion design with efficacy and futility", {
  res <- run_manual_example(gs_design_script(
    "gsdesign oneproportion 0.05 0.1, alpha(0.025) power(0.9) efficacy(obfleming) futility(pocock) nlooks(2) onesided graphbounds",
    "E8",
    c(
      'display "E8_P0=" %16.12g r(p0)',
      'display "E8_PA=" %16.12g r(pa)',
      'display "E8_DELTA=" %16.12g r(delta)',
      'display "E8_TEST=" r(test)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample proportion test")
  expect_manual_output_match(res, "Score z test")
  expect_manual_output_match(res, "H0\\s*=\\s*181\\.12")
  expect_manual_output_match(res, "Ha\\s*=\\s*251\\.76")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1662")
  expect_manual_output_match(res, "N fixed\\s*=\\s*264")
  expect_manual_output_match(res, "N max\\s*=\\s*308")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "2.7965", "0.0026", "0.9521", "0.1705", "154")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "1.9774", "0.0240", "1.9774", "0.0240", "308")))
  expect_identical(manual_tag(res, "E8_METHOD"), "oneproportion")
  expect_identical(manual_tag(res, "E8_TEST"), "score")
  expect_equal(manual_num(res, "E8_P0"), 0.05)
  expect_equal(manual_num(res, "E8_PA"), 0.1)
  expect_equal(manual_num(res, "E8_DELTA"), 0.05)
  expect_equal(manual_num(res, "E8_ESS0"), 181.12, tolerance = 0.01)
  expect_equal(manual_num(res, "E8_ESS1"), 251.76, tolerance = 0.01)
  expect_equal(manual_num(res, "E8_N_FIXED"), 264)
  expect_equal(manual_num(res, "E8_N_MAX"), 308)
  expect_equal(manual_num(res, "E8_STOP"), 2)
  expect_identical(manual_tag(res, "E8_FUTBND"), "pocock")
})

test_that("gs: example 9 two-sample means design with unequal-look information levels", {
  res <- run_manual_example(gs_design_script(
    "gsdesign twomeans 15 20, sd(20) alpha(0.025) power(0.9) efficacy(wtsiatis(0.25)) futility(obfleming) information(30 60 80 100) onesided graphbounds",
    "E9",
    c(
      'display "E9_M1=" %16.12g r(m1)',
      'display "E9_M2=" %16.12g r(m2)',
      'display "E9_SD=" %16.12g r(sd)',
      'display "E9_N1MAX=" %16.12g r(N1_max)',
      'display "E9_N2MAX=" %16.12g r(N2_max)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample means test")
  expect_manual_output_match(res, "H0\\s*=\\s*438\\.96")
  expect_manual_output_match(res, "Ha\\s*=\\s*518\\.27")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1631")
  expect_manual_output_match(res, "N fixed\\s*=\\s*676")
  expect_manual_output_match(res, "N max\\s*=\\s*786")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.30", "2.8703", "0.0021", "-0.5895", "0.7222")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.60", "2.4136", "0.0079", "0.9371", "0.1743")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.80", "2.2461", "0.0123", "1.5933", "0.0555")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("1.00", "2.1243", "0.0168", "2.1243", "0.0168")))
  expect_manual_output_match(res, manual_gs_row_regex(1, c("118", "118", "236")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("236", "236", "472")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("314", "314", "628")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("393", "393", "786")))
  expect_equal(manual_num(res, "E9_M1"), 15)
  expect_equal(manual_num(res, "E9_M2"), 20)
  expect_equal(manual_num(res, "E9_SD"), 20)
  expect_equal(manual_num(res, "E9_ESS0"), 438.96, tolerance = 0.01)
  expect_equal(manual_num(res, "E9_ESS1"), 518.27, tolerance = 0.01)
  expect_equal(manual_num(res, "E9_N1MAX"), 393)
  expect_equal(manual_num(res, "E9_N2MAX"), 393)
  expect_equal(manual_num(res, "E9_NLOOKS"), 4)
  expect_identical(manual_tag(res, "E9_EFFBND"), "wtsiatis")
  expect_equal(manual_num(res, "E9_EFFPARAM"), 0.25)
  expect_identical(manual_tag(res, "E9_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E9_STOP"), 2)
  expect_equal(manual_num(res, "E9_BINDING"), 0)
})

test_that("gs: example 10 two-sample proportions design with error-spending bounds", {
  res <- run_manual_example(gs_design_script(
    "gsdesign twoproportions .5 .6, alpha(0.025) power(0.9) efficacy(errobfleming) futility(hsdecani(-2)) nlooks(3) onesided graphbounds",
    "E10",
    c(
      'display "E10_P1=" %16.12g r(p1)',
      'display "E10_P2=" %16.12g r(p2)',
      'display "E10_DELTA=" %16.12g r(delta)',
      'display "E10_TEST=" r(test)',
      'display "E10_N1MAX=" %16.12g r(N1_max)',
      'display "E10_N2MAX=" %16.12g r(N2_max)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample proportions test")
  expect_manual_output_match(res, "Pearson.*chi-squared test")
  expect_manual_output_match(res, "H0\\s*=\\s*650\\.03")
  expect_manual_output_match(res, "Ha\\s*=\\s*869\\.55")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0665")
  expect_manual_output_match(res, "N fixed\\s*=\\s*1,?038")
  expect_manual_output_match(res, "N max\\s*=\\s*1,?106")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "3.7103", "0.0001", "-0.2418", "0.5955")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "2.5114", "0.0060", "0.9367", "0.1745")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "1.9930", "0.0231", "1.9930", "0.0231")))
  expect_manual_output_match(res, manual_gs_row_regex(1, c("185", "185", "370")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("369", "369", "738")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("553", "553", "1,106")))
  expect_identical(manual_tag(res, "E10_METHOD"), "twoproportions")
  expect_identical(manual_tag(res, "E10_TEST"), "chi2")
  expect_equal(manual_num(res, "E10_P1"), 0.5)
  expect_equal(manual_num(res, "E10_P2"), 0.6)
  expect_equal(manual_num(res, "E10_DELTA"), 0.1)
  expect_equal(manual_num(res, "E10_ESS0"), 650.03, tolerance = 0.01)
  expect_equal(manual_num(res, "E10_ESS1"), 869.55, tolerance = 0.01)
  expect_equal(manual_num(res, "E10_N_FIXED"), 1038)
  expect_equal(manual_num(res, "E10_N_MAX"), 1106)
  expect_equal(manual_num(res, "E10_N1MAX"), 553)
  expect_equal(manual_num(res, "E10_N2MAX"), 553)
  expect_identical(manual_tag(res, "E10_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E10_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E10_FUTPARAM"), -2)
})

test_that("gs: example 11 one-sided log-rank design with error-spending bounds", {
  res <- run_manual_example(gs_design_script(
    'gsdesign logrank 0.8254 0.8625, alpha(0.025) power(0.9) efficacy(errobfleming) futility(kdemets(3)) information(11 16 21 28 34 40 48) onesided graphbounds(xdiminformation xtitle("Months"))',
    "E11",
    c(
      'display "E11_HRATIO=" %16.12g r(hratio)',
      'display "E11_TEST=" r(test)',
      'display "E11_EFFECT=" r(effect)',
      'display "E11_S1=" %16.12g r(s1)',
      'display "E11_S2=" %16.12g r(s2)',
      'display "E11_PRE=" %16.12g r(Pr_E)',
      'display "E11_E_FIXED=" %16.12g r(E_fixed)',
      'display "E11_E_MAX=" %16.12g r(E_max)',
      'display "E11_N1MAX=" %16.12g r(N1_max)',
      'display "E11_N2MAX=" %16.12g r(N2_max)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for two-sample comparison of survivor functions")
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "H0: HR = 1 versus Ha: HR < 1")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.7709")
  expect_manual_output_match(res, "H0\\s*=\\s*378\\.92")
  expect_manual_output_match(res, "Ha\\s*=\\s*469\\.55")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0727")
  expect_manual_output_match(res, "E fixed\\s*=\\s*628")
  expect_manual_output_match(res, "N fixed\\s*=\\s*4,?024")
  expect_manual_output_match(res, "N max\\s*=\\s*4,?316")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.23", "-4.5380", "0.0000", "1.4276", "0.9233", "155")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.33", "-3.7128", "0.0001", "0.7980", "0.7876", "225")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.44", "-3.2081", "0.0007", "0.2509", "0.5991", "295")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.58", "-2.7361", "0.0031", "-0.4339", "0.3322", "393")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("0.71", "-2.4739", "0.0067", "-0.9312", "0.1759", "477")))
  expect_manual_output_match(res, manual_gs_row_regex(6, c("0.83", "-2.2717", "0.0116", "-1.3987", "0.0810", "562")))
  expect_manual_output_match(res, manual_gs_row_regex(7, c("1.00", "-2.0473", "0.0203", "-2.0473", "0.0203", "674")))
  expect_identical(manual_tag(res, "E11_METHOD"), "logrank")
  expect_identical(manual_tag(res, "E11_TEST"), "Freedman")
  expect_identical(manual_tag(res, "E11_EFFECT"), "hratio")
  expect_equal(manual_num(res, "E11_HRATIO"), 0.7709, tolerance = 5e-5)
  expect_equal(manual_num(res, "E11_S1"), 0.8254)
  expect_equal(manual_num(res, "E11_S2"), 0.8625)
  expect_equal(manual_num(res, "E11_PRE"), 0.1560, tolerance = 5e-5)
  expect_equal(manual_num(res, "E11_E_FIXED"), 628)
  expect_equal(manual_num(res, "E11_E_MAX"), 674)
  expect_equal(manual_num(res, "E11_N_FIXED"), 4024)
  expect_equal(manual_num(res, "E11_N_MAX"), 4316)
  expect_equal(manual_num(res, "E11_N1MAX"), 2158)
  expect_equal(manual_num(res, "E11_N2MAX"), 2158)
  expect_equal(manual_num(res, "E11_ESS0"), 378.92, tolerance = 0.01)
  expect_equal(manual_num(res, "E11_ESS1"), 469.55, tolerance = 0.01)
  expect_identical(manual_tag(res, "E11_DIRECTION"), "lower")
  expect_equal(manual_num(res, "E11_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E11_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E11_FUTBND"), "kdemets")
  expect_equal(manual_num(res, "E11_FUTPARAM"), 3)
})

myztest_program <- c(
  "program power_cmd_myztest, rclass",
  "    version 19",
  "    syntax, STDDiff(real) [Alpha(real 0.05) Power(real 0.8) NFRACtional]",
  "    tempname N",
  "    scalar `N' = ((invnormal(`power') + invnormal(1 - `alpha' / 2)) / `stddiff')^2",
  '    if ("`nfractional\'" == "") {',
  "        scalar `N' = ceil(`N')",
  "    }",
  "    return scalar power   = `power'",
  "    return scalar N       = `N'",
  "    return scalar alpha   = `alpha'",
  "    return scalar stddiff = `stddiff'",
  "end"
)

test_that("gs: example 12a user-defined myztest default two-look design", {
  res <- run_manual_example(c(
    myztest_program,
    gs_design_script(
      "gsdesign myztest, stddiff(0.7)",
      "E12A",
      'display "E12A_STDDIFF=" %16.12g r(stddiff)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for myztest")
  expect_manual_output_match(res, "H0\\s*=\\s*16\\.96")
  expect_manual_output_match(res, "Ha\\s*=\\s*15\\.06")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0078")
  expect_manual_output_match(res, "N fixed\\s*=\\s*17")
  expect_manual_output_match(res, "N max\\s*=\\s*17")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "-2.7965", "2.7965", "0.0052", "9")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9774", "1.9774", "0.0480", "17")))
  expect_identical(manual_tag(res, "E12A_METHOD"), "myztest")
  expect_equal(manual_num(res, "E12A_ESS0"), 16.96, tolerance = 0.01)
  expect_equal(manual_num(res, "E12A_ESS1"), 15.06, tolerance = 0.01)
  expect_equal(manual_num(res, "E12A_N_FIXED"), 17)
  expect_equal(manual_num(res, "E12A_N_MAX"), 17)
  expect_equal(manual_num(res, "E12A_STDDIFF"), 0.7)
})

test_that("gs: example 12b user-defined myztest six-look binding futility design", {
  res <- run_manual_example(c(
    myztest_program,
    gs_design_script(
      'gsdesign myztest, stddiff(0.3) alpha(0.1) power(0.9) efficacy(wtsiatis(0.25)) futility(wtsiatis(0.3), binding) information(30 50 70 80 90 100) graphbounds(subtitle("One-sample z test"))',
      "E12B",
      'display "E12B_STDDIFF=" %16.12g r(stddiff)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for myztest")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2596")
  expect_manual_output_match(res, "H0\\s*=\\s*74\\.34")
  expect_manual_output_match(res, "Ha\\s*=\\s*64\\.92")
  expect_manual_output_match(res, "N fixed\\s*=\\s*96")
  expect_manual_output_match(res, "N max\\s*=\\s*120")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.6449")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.30", "-2.4353", "2.4353", "0.0149", ".", ".", ".")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.50", "-2.1434", "2.1434", "0.0321", "-0.6200", "0.6200", "0.5352")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.70", "-1.9704", "1.9704", "0.0488", "-1.1563", "1.1563", "0.2476")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.80", "-1.9057", "1.9057", "0.0567", "-1.3880", "1.3880", "0.1651")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("0.90", "-1.8504", "1.8504", "0.0642", "-1.6022", "1.6022", "0.1091")))
  expect_manual_output_match(res, manual_gs_row_regex(6, c("1.00", "-1.8023", "1.8023", "0.0715", "-1.8023", "1.8023", "0.0715")))
  expect_manual_output_match(res, manual_gs_row_regex(1, c("36")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("60")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("84")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("96")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("108")))
  expect_manual_output_match(res, manual_gs_row_regex(6, c("120")))
  expect_equal(manual_num(res, "E12B_NLOOKS"), 6)
  expect_equal(manual_num(res, "E12B_STOP"), 2)
  expect_equal(manual_num(res, "E12B_BINDING"), 1)
  expect_equal(manual_num(res, "E12B_EFFPARAM"), 0.25)
  expect_equal(manual_num(res, "E12B_FUTPARAM"), 0.3)
  expect_equal(manual_num(res, "E12B_STDDIFF"), 0.3)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gs oracle: example bounds and spending recomputed from formulas", {
  t3 <- (1:3) / 3
  p3 <- manual_classical_efficacy(t3, 0.5, 0.05, 0.9, two_sided = TRUE)
  expect_equal(p3$bounds, rep(2.2895, 3), tolerance = 5e-4)
  expect_equal(p3$info_ratio, 1.1506, tolerance = 5e-4)

  o3 <- manual_classical_efficacy(t3, 0.0, 0.05, 0.9, two_sided = TRUE)
  expect_equal(o3$bounds, c(3.4711, 2.4544, 2.0040), tolerance = 5e-4)
  expect_equal(o3$info_ratio, 1.0161, tolerance = 5e-4)

  # Example 4: one-sided Kim-DeMets efficacy and binding futility solved from scratch.
  k4 <- manual_es_design(
    t3, eff_kind = "kdemets", fut_kind = "kdemets",
    alpha = 0.025, power = 0.9, two_sided = FALSE, binding = TRUE,
    eff_rho = 3, fut_rho = 3
  )
  expect_equal(k4$eff, c(3.1130, 2.4619, 1.9920), tolerance = 5e-4)
  expect_equal(k4$fut, c(-0.7779, 0.7788, 1.9920), tolerance = 5e-4)
  expect_equal(k4$info_ratio, 1.0308, tolerance = 5e-4)
})

test_that("gs oracle: example 7-11 fixed-study sample sizes and boundaries", {
  # Example 7: one-sample mean, unknown SD t test.
  n7 <- power.t.test(delta = 0.5, sd = 2, sig.level = 0.025, power = 0.9,
                     type = "one.sample", alternative = "one.sided")$n
  expect_equal(ceiling(n7), 171)
  o7 <- manual_classical_efficacy(c(0.5, 1), 0.0, 0.025, 0.9, two_sided = FALSE)
  expect_equal(o7$bounds, c(2.7965, 1.9774), tolerance = 5e-4)
  expect_equal(o7$info_ratio, 1.0071, tolerance = 5e-4)

  # Example 8: one-sample score test for proportions.
  p0 <- 0.05; pa <- 0.10
  n8 <- (qnorm(0.975) * sqrt(p0 * (1 - p0)) +
           qnorm(0.9) * sqrt(pa * (1 - pa)))^2 / (pa - p0)^2
  expect_equal(ceiling(n8), 264)

  # Example 9: two-sample means, unknown common SD (two-sample t test).
  n9 <- power.t.test(delta = 5, sd = 20, sig.level = 0.025, power = 0.9,
                     type = "two.sample", alternative = "one.sided")$n
  expect_equal(ceiling(n9), 338)
  expect_equal(2 * ceiling(n9), 676)

  # Example 10: two-sample proportions, Pearson chi-squared.
  p1 <- 0.5; p2 <- 0.6; pbar <- (p1 + p2) / 2
  n10 <- (qnorm(0.975) * sqrt(2 * pbar * (1 - pbar)) +
            qnorm(0.9) * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
  expect_equal(2 * ceiling(n10), 1038)

  # Example 11: one-sided log-rank Freedman events and sample size.
  hr <- log(0.8625) / log(0.8254)
  expect_equal(hr, 0.7709, tolerance = 5e-5)
  E <- (qnorm(0.975) + qnorm(0.9))^2 * (1 + hr)^2 / (1 - hr)^2
  prE <- 1 - (0.8254 + 0.8625) / 2
  expect_equal(prE, 0.15605, tolerance = 1e-6)
  expect_equal(ceiling(E), 628)
  expect_equal(2 * ceiling(E / prE / 2), 4024)
})

test_that("gs oracle: example 12 myztest fixed-study formula", {
  n <- function(stddiff, alpha = 0.05, power = 0.8) {
    ceiling(((qnorm(power) + qnorm(1 - alpha / 2)) / stddiff)^2)
  }
  expect_equal(n(0.7), 17)
  expect_equal(n(0.3, alpha = 0.1, power = 0.9), 96)
})
