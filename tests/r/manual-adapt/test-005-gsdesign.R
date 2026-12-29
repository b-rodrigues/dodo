# Stata 19 Adaptive Designs Reference Manual — gsdesign
# https://www.stata.com/manuals/adaptgsdesign.pdf
#
# Examples 1-4: two-sample means designs with Pocock efficacy (rounded,
# equal-information, fractional), nonbinding and binding futility, the BHAT
# log-rank design, and error-spending log-rank bounds with calendar-time
# information fractions.

gsd_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_POWER_A=" %%16.12g r(power_a)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_NFRACTIONAL=" %%16.12g r(nfractional)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_FIXEDFRAC=" %%16.12g r(N_fixedfrac)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    sprintf('display "%s_N1_MAX=" %%16.12g r(N1_max)', prefix),
    sprintf('display "%s_N2_MAX=" %%16.12g r(N2_max)', prefix),
    sprintf('display "%s_E_FIXED=" %%16.12g r(E_fixed)', prefix),
    sprintf('display "%s_EFRAC_FIXED=" %%16.12g r(Efrac_fixed)', prefix),
    sprintf('display "%s_E_MAX=" %%16.12g r(E_max)', prefix),
    sprintf('display "%s_HRATIO=" %%16.12g r(hratio)', prefix),
    sprintf('display "%s_PRE=" %%16.12g r(Pr_E)', prefix),
    sprintf('display "%s_TEST=" r(test)', prefix),
    sprintf('display "%s_EFFECT=" r(effect)', prefix),
    extras
  )
}

test_that("gsdesign: example 1a two-sample means Pocock design with rounded looks", {
  res <- run_manual_example(c(
    gsd_tags(
      "gsdesign twomeans 0, diff(1) sd(2) knownsds power(0.9) efficacy(pocock) nlooks(5) graphbounds",
      "E1A",
      c(
        'display "E1A_DESIGN_ROWS=" %16.12g rowsof(r(design))',
        'display "E1A_SS_ROWS=" %16.12g rowsof(r(sampsize))'
      )
    ),
    'graph export "bounds.svg", replace'
  ), allow_gui_noop = FALSE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample means test")
  expect_manual_output_match(res, "z test assuming sd1 = sd2 = sd")
  expect_manual_output_match(res, "H0: m2 = m1 versus Ha: m2 != m1")
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*1\\.0000")
  expect_manual_output_match(res, "m1\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "m2\\s*=\\s*1\\.0000")
  expect_manual_output_match(res, "diff\\s*=\\s*1\\.0000")
  expect_manual_output_match(res, "sd\\s*=\\s*2\\.0000")
  expect_manual_output_match(res, "H0\\s*=\\s*199\\.00")
  expect_manual_output_match(res, "Ha\\s*=\\s*115\\.43")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2066")
  expect_manual_output_match(res, "N fixed\\s*=\\s*170")
  expect_manual_output_match(res, "N max\\s*=\\s*204")
  expect_manual_output_match(res, "N1 max\\s*=\\s*102")
  expect_manual_output_match(res, "N2 max\\s*=\\s*102")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  fracs <- c("0.20", "0.40", "0.60", "0.80", "1.00")
  n1 <- c("21", "41", "61", "82", "102")
  ntot <- c("42", "82", "122", "164", "204")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(fracs[i], "-2.4132", "2.4132", "0.0158", n1[i], n1[i], ntot[i])))
  }
  expect_identical(manual_tag(res, "E1A_METHOD"), "twomeans")
  expect_equal(manual_num(res, "E1A_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1A_POWER"), 0.9)
  expect_equal(manual_num(res, "E1A_BETA"), 0.1)
  expect_equal(manual_num(res, "E1A_NLOOKS"), 5)
  expect_equal(manual_num(res, "E1A_STOP"), 1)
  expect_equal(manual_num(res, "E1A_BINDING"), 0)
  expect_equal(manual_num(res, "E1A_NFRACTIONAL"), 0)
  expect_identical(manual_tag(res, "E1A_DIRECTION"), "two-sided")
  expect_identical(manual_tag(res, "E1A_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1A_INFO_RATIO"), 1.2066, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1A_Z_FIXED"), 1.959964, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1A_ESS0"), 199.00, tolerance = 0.01)
  expect_equal(manual_num(res, "E1A_ESS1"), 115.43, tolerance = 0.01)
  expect_equal(manual_num(res, "E1A_N_FIXED"), 170)
  expect_equal(manual_num(res, "E1A_N_FIXEDFRAC"), 168.12, tolerance = 0.01)
  expect_equal(manual_num(res, "E1A_N_MAX"), 204)
  expect_equal(manual_num(res, "E1A_N1_MAX"), 102)
  expect_equal(manual_num(res, "E1A_N2_MAX"), 102)
  expect_equal(manual_num(res, "E1A_DESIGN_ROWS"), 5)
  expect_equal(manual_num(res, "E1A_SS_ROWS"), 5)
  expect_manual_plot_saved(res, "bounds.svg")
})

test_that("gsdesign: example 1b Pocock design with nlooks(equal)", {
  res <- run_manual_example(gsd_tags(
    "gsdesign twomeans 0, diff(1) sd(2) knownsds power(0.9) efficacy(pocock) nlooks(5, equal)",
    "E1B",
    c(
      'display "E1B_POWER_PCT=" %16.12g (r(power_a) * 100)',
      'display "E1B_DESIGN_ROWS=" %16.12g rowsof(r(design))'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "H0\\s*=\\s*204\\.80")
  expect_manual_output_match(res, "Ha\\s*=\\s*116\\.94")
  expect_manual_output_match(res, "N fixed\\s*=\\s*170")
  expect_manual_output_match(res, "N max\\s*=\\s*210")
  expect_manual_output_match(res, "N1 max\\s*=\\s*105")
  expect_manual_output_match(res, "N2 max\\s*=\\s*105")
  fracs <- c("0.20", "0.40", "0.60", "0.80", "1.00")
  n1 <- c("21", "42", "63", "84", "105")
  ntot <- c("42", "84", "126", "168", "210")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(fracs[i], "-2.4132", "2.4132", "0.0158", n1[i], n1[i], ntot[i])))
  }
  expect_equal(manual_num(res, "E1B_POWER_PCT"), 91.020745, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1B_POWER_A"), 0.91020745, tolerance = 1e-6)
  expect_equal(manual_num(res, "E1B_N_FIXEDFRAC"), 168.12, tolerance = 0.01)
  expect_equal(manual_num(res, "E1B_N_MAX"), 210)
  expect_equal(manual_num(res, "E1B_DESIGN_ROWS"), 5)
})

test_that("gsdesign: example 1c fractional sample sizes with nfractional", {
  res <- run_manual_example(gsd_tags(
    "gsdesign twomeans 0, diff(1) sd(2) knownsds nfractional power(0.9) efficacy(pocock) nlooks(5)",
    "E1C",
    c(
      'display "E1C_POWER_PCT=" %16.12g (r(power_a) * 100)',
      'display "E1C_DESIGN_ROWS=" %16.12g rowsof(r(design))'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "H0\\s*=\\s*197\\.83")
  expect_manual_output_match(res, "Ha\\s*=\\s*115\\.15")
  expect_manual_output_match(res, "N fixed\\s*=\\s*168\\.12")
  expect_manual_output_match(res, "N max\\s*=\\s*202\\.85")
  expect_manual_output_match(res, "N1 max\\s*=\\s*101\\.43")
  expect_manual_output_match(res, "N2 max\\s*=\\s*101\\.43")
  # Stata formats fractional look sample sizes to 5 significant figures (e.g.
  # 20.285 and 101.43), while header N fixed / N max use fixed 2-decimal format.
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.20", "-2.4132", "2.4132", "0.0158", "20.285", "20.285", "40.571")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.40", "-2.4132", "2.4132", "0.0158", "40.571", "40.571", "81.141")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.60", "-2.4132", "2.4132", "0.0158", "60.856", "60.856", "121.71")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.80", "-2.4132", "2.4132", "0.0158", "81.141", "81.141", "162.28")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("1.00", "-2.4132", "2.4132", "0.0158", "101.43", "101.43", "202.85")))
  expect_equal(manual_num(res, "E1C_NFRACTIONAL"), 1)
  expect_equal(manual_num(res, "E1C_N_FIXED"), 168.12, tolerance = 0.01)
  expect_equal(manual_num(res, "E1C_N_FIXEDFRAC"), 168.12, tolerance = 0.01)
  expect_equal(manual_num(res, "E1C_N_MAX"), 202.85, tolerance = 0.01)
  expect_equal(manual_num(res, "E1C_POWER_PCT"), 90.003222, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1C_DESIGN_ROWS"), 5)
})

test_that("gsdesign: example 2a Pocock efficacy with nonbinding futility", {
  res <- run_manual_example(gsd_tags(
    "gsdesign twomeans 0, diff(1) sd(2) knownsds power(0.9) efficacy(pocock) futility(pocock) nlooks(5) graphbounds",
    "E2A"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "Futility:\\s*Pocock,\\s*nonbinding")
  expect_manual_output_match(res, "H0\\s*=\\s*124\\.55")
  expect_manual_output_match(res, "Ha\\s*=\\s*132\\.66")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.5966")
  expect_manual_output_match(res, "N fixed\\s*=\\s*170")
  expect_manual_output_match(res, "N max\\s*=\\s*270")
  expect_manual_output_match(res, "N1 max\\s*=\\s*135")
  expect_manual_output_match(res, "N2 max\\s*=\\s*135")
  eff_frac <- c("0.20", "0.40", "0.60", "0.80", "1.00")
  fut_hi <- c("0.1490", "0.9078", "1.4900", "1.9808", "2.4132")
  fut_p <- c("0.8815", "0.3640", "0.1362", "0.0476", "0.0158")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(
      eff_frac[i], "-2.4132", "2.4132", "0.0158",
      paste0("-", fut_hi[i]), fut_hi[i], fut_p[i]
    )))
  }
  n1 <- c("27", "54", "81", "108", "135")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(n1[i], n1[i], as.character(2 * 27 * i))))
  }
  expect_equal(manual_num(res, "E2A_STOP"), 2)
  expect_equal(manual_num(res, "E2A_BINDING"), 0)
  expect_identical(manual_tag(res, "E2A_FUTBND"), "pocock")
  expect_equal(manual_num(res, "E2A_ESS0"), 124.55, tolerance = 0.01)
  expect_equal(manual_num(res, "E2A_ESS1"), 132.66, tolerance = 0.01)
  expect_equal(manual_num(res, "E2A_INFO_RATIO"), 1.5966, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2A_N_MAX"), 270)
})

test_that("gsdesign: example 2b Pocock efficacy with binding futility", {
  res <- run_manual_example(gsd_tags(
    "gsdesign twomeans 0, diff(1) sd(2) knownsds power(0.9) efficacy(pocock) futility(pocock, binding) nlooks(5)",
    "E2B"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*Pocock,\\s*binding")
  expect_manual_output_match(res, "H0\\s*=\\s*120\\.18")
  expect_manual_output_match(res, "Ha\\s*=\\s*113\\.00")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.5453")
  expect_manual_output_match(res, "N fixed\\s*=\\s*170")
  expect_manual_output_match(res, "N max\\s*=\\s*260")
  expect_manual_output_match(res, "N1 max\\s*=\\s*130")
  expect_manual_output_match(res, "N2 max\\s*=\\s*130")
  eff_frac <- c("0.20", "0.40", "0.60", "0.80", "1.00")
  fut_hi <- c("0.1290", "0.8754", "1.4482", "1.9310", "2.3564")
  fut_p <- c("0.8974", "0.3813", "0.1476", "0.0535", "0.0185")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(
      eff_frac[i], "-2.3564", "2.3564", "0.0185",
      paste0("-", fut_hi[i]), fut_hi[i], fut_p[i]
    )))
  }
  n1 <- c("26", "52", "78", "104", "130")
  for (i in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(i, c(n1[i], n1[i], as.character(2 * 26 * i))))
  }
  expect_equal(manual_num(res, "E2B_STOP"), 2)
  expect_equal(manual_num(res, "E2B_BINDING"), 1)
  expect_equal(manual_num(res, "E2B_ESS0"), 120.18, tolerance = 0.01)
  expect_equal(manual_num(res, "E2B_ESS1"), 113.00, tolerance = 0.01)
  expect_equal(manual_num(res, "E2B_INFO_RATIO"), 1.5453, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2B_N_MAX"), 260)
})

test_that("gsdesign: example 3 BHAT log-rank design with O'Brien-Fleming efficacy", {
  res <- run_manual_example(gsd_tags(
    "gsdesign logrank 0.8254 0.8625, power(0.9) efficacy(obfleming) nlooks(7) graphbounds",
    "E3",
    c(
      'display "E3_S1=" %16.12g r(s1)',
      'display "E3_S2=" %16.12g r(s2)',
      'display "E3_DELTA=" %16.12g r(delta)',
      'display "E3_N1MAX=" %16.12g r(N1_max)',
      'display "E3_N2MAX=" %16.12g r(N2_max)',
      'display "E3_DESIGN_ROWS=" %16.12g rowsof(r(design))'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for two-sample comparison of survivor functions")
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "H0: HR = 1 versus Ha: HR != 1")
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.7709\\s+\\(hazard ratio\\)")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.7709")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.8254")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.8625")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.1560")
  expect_manual_output_match(res, "H0\\s*=\\s*642\\.71")
  expect_manual_output_match(res, "Ha\\s*=\\s*459\\.40")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0323")
  expect_manual_output_match(res, "E fixed\\s*=\\s*628")
  expect_manual_output_match(res, "N fixed\\s*=\\s*4,?024")
  expect_manual_output_match(res, "N max\\s*=\\s*4,?152")
  expect_manual_output_match(res, "N1 max\\s*=\\s*2,?076")
  expect_manual_output_match(res, "N2 max\\s*=\\s*2,?076")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  rows <- list(
    c("0.14", "-5.4590", "5.4590", "0.0000", "93"),
    c("0.29", "-3.8601", "3.8601", "0.0001", "186"),
    c("0.43", "-3.1518", "3.1518", "0.0016", "278"),
    c("0.57", "-2.7295", "2.7295", "0.0063", "371"),
    c("0.71", "-2.4413", "2.4413", "0.0146", "463"),
    c("0.86", "-2.2286", "2.2286", "0.0258", "556"),
    c("1.00", "-2.0633", "2.0633", "0.0391", "648")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_identical(manual_tag(res, "E3_METHOD"), "logrank")
  expect_identical(manual_tag(res, "E3_TEST"), "Freedman")
  expect_identical(manual_tag(res, "E3_EFFECT"), "hratio")
  expect_identical(manual_tag(res, "E3_DIRECTION"), "two-sided")
  expect_identical(manual_tag(res, "E3_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "E3_NLOOKS"), 7)
  expect_equal(manual_num(res, "E3_STOP"), 1)
  expect_equal(manual_num(res, "E3_ONESIDED"), 0)
  expect_equal(manual_num(res, "E3_HRATIO"), 0.7709, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_S1"), 0.8254)
  expect_equal(manual_num(res, "E3_S2"), 0.8625)
  expect_equal(manual_num(res, "E3_PRE"), 0.1560, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_ESS0"), 642.71, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 459.40, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0323, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_E_FIXED"), 628)
  expect_equal(manual_num(res, "E3_EFRAC_FIXED"), 627.6352, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_E_MAX"), 648)
  expect_equal(manual_num(res, "E3_N_FIXED"), 4024)
  expect_equal(manual_num(res, "E3_N_MAX"), 4152)
  expect_equal(manual_num(res, "E3_N1_MAX"), 2076)
  expect_equal(manual_num(res, "E3_N2_MAX"), 2076)
  expect_equal(manual_num(res, "E3_DESIGN_ROWS"), 7)
})

test_that("gsdesign: example 4 BHAT log-rank design with error-spending efficacy", {
  res <- run_manual_example(gsd_tags(
    'gsdesign logrank 0.8254 0.8625, power(0.9) efficacy(errobfleming) information(11 16 21 28 34 40 48) graphbounds(xdiminformation xtitle("Months"))',
    "E4",
    c(
      'display "E4_S1=" %16.12g r(s1)',
      'display "E4_S2=" %16.12g r(s2)',
      'display "E4_DELTA=" %16.12g r(delta)',
      'display "E4_N1MAX=" %16.12g r(N1_max)',
      'display "E4_N2MAX=" %16.12g r(N2_max)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.7709")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.7709")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.8254")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.8625")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.1560")
  expect_manual_output_match(res, "H0\\s*=\\s*641\\.04")
  expect_manual_output_match(res, "Ha\\s*=\\s*461\\.13")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0280")
  expect_manual_output_match(res, "E fixed\\s*=\\s*628")
  expect_manual_output_match(res, "N fixed\\s*=\\s*4,?024")
  expect_manual_output_match(res, "N max\\s*=\\s*4,?136")
  expect_manual_output_match(res, "N1 max\\s*=\\s*2,?068")
  expect_manual_output_match(res, "N2 max\\s*=\\s*2,?068")
  rows <- list(
    c("0.23", "-4.5380", "4.5380", "0.0000", "148"),
    c("0.33", "-3.7128", "3.7128", "0.0002", "216"),
    c("0.44", "-3.2081", "3.2081", "0.0013", "283"),
    c("0.58", "-2.7361", "2.7361", "0.0062", "377"),
    c("0.71", "-2.4739", "2.4739", "0.0134", "458"),
    c("0.83", "-2.2717", "2.2717", "0.0231", "538"),
    c("1.00", "-2.0473", "2.0473", "0.0406", "646")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_identical(manual_tag(res, "E4_METHOD"), "logrank")
  expect_identical(manual_tag(res, "E4_EFFBND"), "errobfleming")
  expect_equal(manual_num(res, "E4_NLOOKS"), 7)
  expect_equal(manual_num(res, "E4_HRATIO"), 0.7709, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_PRE"), 0.1560, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_ESS0"), 641.04, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_ESS1"), 461.13, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_INFO_RATIO"), 1.0280, tolerance = 5e-4)
  expect_equal(manual_num(res, "E4_E_FIXED"), 628)
  expect_equal(manual_num(res, "E4_EFRAC_FIXED"), 627.6352, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_E_MAX"), 646)
  expect_equal(manual_num(res, "E4_N_MAX"), 4136)
  expect_equal(manual_num(res, "E4_N1_MAX"), 2068)
  expect_equal(manual_num(res, "E4_N2_MAX"), 2068)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign oracle: example 1 Pocock boundaries, fixed N, and information ratio", {
  t5 <- (1:5) / 5
  p <- manual_classical_efficacy(t5, 0.5, 0.05, 0.9, two_sided = TRUE)
  expect_equal(p$bounds, rep(2.4132, 5), tolerance = 5e-4)
  expect_equal(p$info_ratio, 1.2066, tolerance = 5e-4)

  # Two-sample z test with known SD: total fixed N = 4 (z_{1-a/2}+z_b)^2 sd^2 / diff^2.
  F <- 4 * (qnorm(0.975) + qnorm(0.9))^2 * 2^2
  expect_equal(F, 168.12, tolerance = 0.01)
  expect_equal(p$F * 16, F, tolerance = 0.01)
  expect_equal(F * p$info_ratio, 202.85, tolerance = 0.05)

  # Fractional look sample sizes.
  expect_equal(F * t5, c(33.623, 67.246, 100.87, 134.49, 168.12), tolerance = 0.01)
  expect_equal(F * p$info_ratio * t5, c(40.571, 81.141, 121.71, 162.28, 202.85), tolerance = 0.01)
})

test_that("gsdesign oracle: example 1b equal increments multiply each look up to 21 per arm", {
  # Enforcing equal increments rounds per-arm sample size at each look to a
  # multiple of 21 (ceil(101.43/5) = 21), giving N max = 2 * 105 = 210.
  p <- manual_classical_efficacy((1:5) / 5, 0.5, 0.05, 0.9, two_sided = TRUE)
  expect_equal(p$info_ratio, 1.2066, tolerance = 5e-4)
  expect_equal(2 * 5 * ceiling(101.43 / 5), 210)
})

test_that("gsdesign oracle: examples 2a and 2b Pocock futility (nonbinding and binding)", {
  t5 <- (1:5) / 5
  F_n <- 4 * (qnorm(0.975) + qnorm(0.9))^2 * 2^2

  d2a <- manual_classical_design(t5, delta_e = 0.5, delta_f = 0.5,
                                 alpha = 0.05, power = 0.9,
                                 two_sided = TRUE, binding = FALSE)
  expect_equal(d2a$info_ratio, 1.5966, tolerance = 5e-4)
  expect_equal(d2a$eff, rep(2.4132, 5), tolerance = 5e-4)
  expect_equal(d2a$fut, c(0.1490, 0.9078, 1.4900, 1.9808, 2.4132), tolerance = 5e-4)
  expect_equal(2 * ceiling(F_n * d2a$info_ratio / 2), 270)

  d2b <- manual_classical_design(t5, delta_e = 0.5, delta_f = 0.5,
                                 alpha = 0.05, power = 0.9,
                                 two_sided = TRUE, binding = TRUE)
  expect_equal(d2b$info_ratio, 1.5453, tolerance = 5e-4)
  expect_equal(d2b$eff, rep(2.3564, 5), tolerance = 5e-4)
  expect_equal(d2b$fut, c(0.1290, 0.8754, 1.4482, 1.9310, 2.3564), tolerance = 5e-4)
  expect_equal(2 * ceiling(F_n * d2b$info_ratio / 2), 260)
})

test_that("gsdesign oracle: example 3 BHAT fixed events, sample size, and rounded-look ESS", {
  hr <- log(0.8625) / log(0.8254)
  expect_equal(hr, 0.7709, tolerance = 5e-5)
  Efix <- (qnorm(0.975) + qnorm(0.9))^2 * (1 + hr)^2 / (1 - hr)^2
  prE <- 1 - (0.8254 + 0.8625) / 2
  expect_equal(Efix, 627.6352, tolerance = 0.01)
  expect_equal(prE, 0.15605, tolerance = 5e-6)
  expect_equal(ceiling(Efix), 628)
  expect_equal(2 * ceiling(Efix / prE / 2), 4024)

  t7 <- (1:7) / 7
  o <- manual_classical_efficacy(t7, 0, 0.05, 0.9, two_sided = TRUE)
  expect_equal(o$bounds, c(5.4590, 3.8601, 3.1518, 2.7295, 2.4413, 2.2286, 2.0633), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.0323, tolerance = 5e-4)

  # Stata computes ESS0 and ESS1 from the rounded look-by-look events and
  # attained information fractions Ek / Emax.
  Ek <- c(93, 186, 278, 371, 463, 556, 648)
  tk <- Ek / Ek[7]
  p0 <- manual_gs_probs(tk, -o$eff, o$eff, ignore_futility = TRUE, mu = 0)
  p1 <- manual_gs_probs(tk, -o$eff, o$eff, ignore_futility = TRUE, mu = sqrt(o$F * Ek[7] / Efix))
  expect_equal(manual_expected_sample_size(Ek, p0$eff), 642.71, tolerance = 0.01)
  expect_equal(manual_expected_sample_size(Ek, p1$eff), 459.40, tolerance = 0.01)
})

test_that("gsdesign oracle: example 4 error-spending O'Brien-Fleming bounds and info ratio", {
  t7 <- c(11, 16, 21, 28, 34, 40, 48) / 48
  es <- manual_es_efficacy(t7, "obfleming", 0.05, 0.9, two_sided = TRUE)
  expect_equal(es$bounds, c(4.5380, 3.7128, 3.2081, 2.7361, 2.4739, 2.2717, 2.0473), tolerance = 5e-4)
  expect_equal(es$info_ratio, 1.0280, tolerance = 5e-4)
  Efix <- 627.6352
  prE <- 1 - (0.8254 + 0.8625) / 2
  expect_equal(Efix * es$info_ratio, 645.2, tolerance = 0.2)
  # Stata scales fractional Efrac_fixed / Pr_E by info_ratio (4136) rather
  # than dividing rounded E_max = 646 by Pr_E (which would give 4140).
  expect_equal(2 * ceiling(Efix * es$info_ratio / prE / 2), 4136)
})
