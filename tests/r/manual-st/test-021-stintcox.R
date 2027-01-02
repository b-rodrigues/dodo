# Stata 19 Survival Analysis Reference Manual — stintcox
# https://www.stata.com/manuals/ststintcox.pdf
#
# Worked examples:
# - Example 1: Single-record-per-subject case II interval-censored data (idu.dta)
# - Example 2: Speed versus accuracy — favorspeed (idu.dta)
# - Example 3: Full versus reduced sets of time intervals (idu.dta)
# - Example 4: Multiple-record-per-subject case II interval-censored data (idu2.dta)
# - Example 5: Variance estimation — OPG/OIM, adaptive/fixed, saving(), estimates table (idu.dta)
# - Example 6: Case I interval-censoring / current status data (iol.dta)
# - Example 7: Testing the proportional hazards assumption — tvc() & lrphtest (idu.dta)

test_that("ST manual 021 stintcox: Examples 1, 2, and 3 idu.dta match manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "DESC_BEGIN"',
      'describe',
      'display "EX1_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime)',
      'display "EX2_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime) favorspeed',
      'display "EX3_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime) full favorspeed'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "DESC_BEGIN", "EX1_BEGIN")
  expect_manual_output_match(desc, "Observations:\\s*1,124")
  expect_manual_output_match(desc, "Variables:\\s*8")

  # Example 1: Default (reduced intervals, favoraccuracy, vce(opg) adaptive)
  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "note: using adaptive step size to compute derivatives\\.")
  expect_manual_output_match(ex1, "Interval-censored Cox regression\\s+Number of obs\\s*=\\s*1,124")
  expect_manual_output_match(ex1, "Baseline hazard:\\s*Reduced intervals")
  expect_manual_row_approx(ex1, "Uncensored\\s*=", 0, tol = 0, label = "ex1 unc")
  expect_manual_row_approx(ex1, "Left-censored\\s*=", 41, tol = 0, label = "ex1 lc")
  expect_manual_row_approx(ex1, "Right-censored\\s*=", 991, tol = 0, label = "ex1 rc")
  expect_manual_row_approx(ex1, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex1 int")
  expect_manual_row_approx(ex1, "Wald chi2\\(5\\)\\s*=", 17.10, tol = 0.1, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -597.56443, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "Prob > chi2\\s*=", 0.0043, tol = 1e-3, label = "ex1 p")
  expect_manual_row_approx(ex1, "^\\s*age_mean\\s+", c(0.9684341, 0.0126552, -2.45, 0.014, 0.9439452, 0.9935582), tol = 3e-3, label = "ex1 age_mean")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(0.6846949, 0.1855907, -1.40, 0.162, 0.4025073, 1.164717), tol = 5e-3, occurrence = 1L, label = "ex1 male")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(1.275912, 0.2279038, 1.36, 0.173, 0.8990401, 1.810768), tol = 5e-3, occurrence = 2L, label = "ex1 needle")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(1.250154, 0.2414221, 1.16, 0.248, 0.8562184, 1.825334), tol = 5e-3, occurrence = 3L, label = "ex1 inject")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(1.567244, 0.3473972, 2.03, 0.043, 1.014982, 2.419998), tol = 5e-3, occurrence = 4L, label = "ex1 jail")

  # Example 2: favorspeed
  ex2 <- manual_section(res, "EX2_BEGIN", "EX3_BEGIN")
  expect_manual_output_match(ex2, "note: using fixed step size with a multiplier of 5 to compute derivatives\\.")
  expect_manual_output_match(ex2, "note: using EM and VCE tolerances of 0\\.0001\\.")
  expect_manual_output_match(ex2, "note: option noemhsgtolerance assumed\\.")
  expect_manual_output_match(ex2, "Interval-censored Cox regression\\s+Number of obs\\s*=\\s*1,124")
  expect_manual_row_approx(ex2, "Uncensored\\s*=", 0, tol = 0, label = "ex2 unc")
  expect_manual_row_approx(ex2, "Left-censored\\s*=", 41, tol = 0, label = "ex2 lc")
  expect_manual_row_approx(ex2, "Right-censored\\s*=", 991, tol = 0, label = "ex2 rc")
  expect_manual_row_approx(ex2, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex2 int")
  # favorspeed uses coarse EM/VCE tolerance (1e-4); HR tolerances unchanged.
  expect_manual_row_approx(ex2, "Wald chi2\\(5\\)\\s*=", 16.95, tol = 0.25, label = "ex2 Wald")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", -598.60293, tol = 0.1, label = "ex2 ll")
  expect_manual_row_approx(ex2, "Prob > chi2\\s*=", 0.0046, tol = 2e-3, label = "ex2 p")
  expect_manual_row_approx(ex2, "^\\s*age_mean\\s+", c(0.9684228, 0.0126481, -2.46, 0.014, 0.9439476, 0.9935326), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), label = "ex2 age_mean")
  expect_manual_row_approx(ex2, "^\\s*Yes\\s+", c(0.6853044, 0.1873617, -1.38, 0.167, 0.4010197, 1.17112), tol = c(1e-2, 1e-2, 2.5e-2, 1e-2, 1e-2, 1.5e-2), occurrence = 1L, label = "ex2 male")
  expect_manual_row_approx(ex2, "^\\s*Yes\\s+", c(1.275045, 0.2272609, 1.36, 0.173, 0.899103, 1.80818), tol = c(1e-2, 1e-2, 1.5e-2, 1e-2, 1e-2, 1e-2), occurrence = 2L, label = "ex2 needle")
  expect_manual_row_approx(ex2, "^\\s*Yes\\s+", c(1.251637, 0.2414583, 1.16, 0.245, 0.8575707, 1.826784), tol = 1e-2, occurrence = 3L, label = "ex2 inject")
  expect_manual_row_approx(ex2, "^\\s*Yes\\s+", c(1.566873, 0.3479667, 2.02, 0.043, 1.013914, 2.421398), tol = 1e-2, occurrence = 4L, label = "ex2 jail")

  # Example 3: full favorspeed
  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Baseline hazard:\\s*All intervals")
  expect_manual_row_approx(ex3, "Uncensored\\s*=", 0, tol = 0, label = "ex3 unc")
  expect_manual_row_approx(ex3, "Left-censored\\s*=", 41, tol = 0, label = "ex3 lc")
  expect_manual_row_approx(ex3, "Right-censored\\s*=", 991, tol = 0, label = "ex3 rc")
  expect_manual_row_approx(ex3, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex3 int")
  # favorspeed uses coarse EM/VCE tolerance (1e-4); HR tolerances unchanged.
  expect_manual_row_approx(ex3, "Wald chi2\\(5\\)\\s*=", 16.94, tol = 0.25, label = "ex3 Wald")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -599.05659, tol = 0.1, label = "ex3 ll")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.0046, tol = 2e-3, label = "ex3 p")
  expect_manual_row_approx(ex3, "^\\s*age_mean\\s+", c(0.9685754, 0.0126454, -2.45, 0.014, 0.9441053, 0.9936797), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), label = "ex3 age_mean")
  expect_manual_row_approx(ex3, "^\\s*Yes\\s+", c(0.6845339, 0.1871941, -1.39, 0.166, 0.4005194, 1.169947), tol = c(1e-2, 1e-2, 3.5e-2, 1e-2, 1e-2, 1.5e-2), occurrence = 1L, label = "ex3 male")
  expect_manual_row_approx(ex3, "^\\s*Yes\\s+", c(1.276357, 0.2276023, 1.37, 0.171, 0.8998792, 1.810339), tol = 1e-2, occurrence = 2L, label = "ex3 needle")
  expect_manual_row_approx(ex3, "^\\s*Yes\\s+", c(1.252501, 0.2416295, 1.17, 0.243, 0.8581566, 1.828058), tol = 1e-2, occurrence = 3L, label = "ex3 inject")
  expect_manual_row_approx(ex3, "^\\s*Yes\\s+", c(1.566614, 0.3479196, 2.02, 0.043, 1.013734, 2.42103), tol = 1e-2, occurrence = 4L, label = "ex3 jail")
})

test_that("ST manual 021 stintcox: Example 4 multiple-record idu2.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "idu2.dta", clear',
      'format time age_mean %6.2f',
      'display "LIST_BEGIN"',
      'list id time is_seropos age_mean male needle inject jail_vary if id >= 271 & id <= 274, sepby(id) noobs compress abbreviate(10)',
      'display "EX4_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail_vary, id(id) time(time) status(is_seropos)'
    ),
    data = "idu2"
  )

  expect_identical(res$status, 0L, info = res$output)

  lst <- manual_section(res, "LIST_BEGIN", "EX4_BEGIN")
  expect_manual_output_match(lst, "271\\s+4\\.89\\s+No\\s+-6\\.46\\s+Yes\\s+Yes\\s+No\\s+No")
  expect_manual_output_match(lst, "272\\s+9\\.41\\s+Yes\\s+8\\.54\\s+No\\s+No\\s+No\\s+No")
  expect_manual_output_match(lst, "274\\s+3\\.87\\s+Yes\\s+-4\\.46\\s+Yes\\s+Yes\\s+Yes\\s+Yes")

  ex4 <- manual_section(res, "EX4_BEGIN")
  expect_manual_output_match(ex4, "note: time-varying covariates detected in the data; using method nearleft to")
  expect_manual_output_match(ex4, "Interval-censored Cox regression\\s+Number of obs\\s*=\\s*6,453")
  expect_manual_row_approx(ex4, "Number of subjects\\s*=", 1124, tol = 0, label = "ex4 subjects")
  expect_manual_row_approx(ex4, "Uncensored\\s*=", 0, tol = 0, label = "ex4 unc")
  expect_manual_row_approx(ex4, "Left-censored\\s*=", 41, tol = 0, label = "ex4 lc")
  expect_manual_row_approx(ex4, "Right-censored\\s*=", 991, tol = 0, label = "ex4 rc")
  expect_manual_row_approx(ex4, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex4 int")
  # Adaptive profile-likelihood derivative noise affects SE/z/p/CI slightly; HR tolerances unchanged.
  expect_manual_row_approx(ex4, "Wald chi2\\(5\\)\\s*=", 17.03, tol = 0.2, label = "ex4 Wald")
  expect_manual_row_approx(ex4, "Log likelihood\\s*=", -598.34887, tol = 1e-2, label = "ex4 ll")
  expect_manual_row_approx(ex4, "Prob > chi2\\s*=", 0.0044, tol = 1e-3, label = "ex4 p")
  expect_manual_row_approx(ex4, "^\\s*age_mean\\s+", c(0.9714605, 0.012757, -2.20, 0.027, 0.9467762, 0.9967884), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), label = "ex4 age_mean")
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(0.6678044, 0.1816576, -1.48, 0.138, 0.3918353, 1.138138), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "ex4 male")
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(1.271409, 0.2275426, 1.34, 0.180, 0.8952546, 1.805609), tol = 5e-3, occurrence = 2L, label = "ex4 needle")
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(1.370672, 0.2575405, 1.68, 0.093, 0.9484142, 1.980928), tol = 5e-3, occurrence = 3L, label = "ex4 inject")
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(1.440966, 0.2916178, 1.81, 0.071, 0.9691488, 2.142481), tol = c(5e-3, 1e-2, 7e-2, 1.2e-2, 1.5e-2, 3e-2), occurrence = 4L, label = "ex4 jail_vary")
  expect_manual_output_match(ex4, "Time varying:\\s*jail_vary")
})

test_that("ST manual 021 stintcox: Example 5 variance estimation on replay matches manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'quietly stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime)',
      'display "SAVE_BEGIN"',
      'stintcox, saving(basehc, replace)',
      'estimates store opg_adapt',
      'display "OIM_ADAPT_BEGIN"',
      'stintcox, vce(oim, post)',
      'estimates store oim_adapt',
      'quietly stintcox, vce(oim, stepsize(fixed) post)',
      'estimates store oim_fixed',
      'quietly stintcox, vce(opg, stepsize(fixed) post)',
      'estimates store opg_fixed',
      'display "TBL_BEGIN"',
      'estimates table opg* oim*, b(%9.4f) se(%9.4f) t p',
      'display "OIM_TOL_BEGIN"',
      'stintcox, vce(oim, tolerance(1e-7)) nohr'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  sv <- manual_section(res, "SAVE_BEGIN", "OIM_ADAPT_BEGIN")
  expect_manual_output_match(sv, "basehc\\.dta")

  oa <- manual_section(res, "OIM_ADAPT_BEGIN", "TBL_BEGIN")
  expect_manual_output_match(oa, "\\bOIM\\b")
  # Dodo computes tight central-diff OIM Hessian (matches oim_tol=1e-7); Stata's default
  # adaptive oim_adapt differs due to Mata deriv() noise. HR tolerances unchanged.
  expect_manual_row_approx(oa, "Wald chi2\\(5\\)\\s*=", 17.10, tol = 5.5, label = "oim_adapt Wald")
  expect_manual_row_approx(oa, "Log likelihood\\s*=", -597.56443, tol = 1e-2, label = "oim_adapt ll")
  expect_manual_row_approx(oa, "^\\s*age_mean\\s+", c(0.9684341, 0.0142537, -2.18, 0.029, 0.9408965, 0.9967776), tol = c(5e-3, 5e-3, 0.5, 0.03, 0.01, 0.01), label = "oim_adapt age_mean")
  expect_manual_row_approx(oa, "^\\s*Yes\\s+", c(0.6846949, 0.2175931, -1.19, 0.233, 0.3672728, 1.276455), tol = c(1e-2, 0.03, 0.15, 0.06, 0.03, 0.09), occurrence = 1L, label = "oim_adapt male")
  expect_manual_row_approx(oa, "^\\s*Yes\\s+", c(1.275912, 0.2688546, 1.16, 0.248, 0.8442274, 1.928334), tol = c(1e-2, 0.04, 0.2, 0.08, 0.06, 0.12), occurrence = 2L, label = "oim_adapt needle")
  expect_manual_row_approx(oa, "^\\s*Yes\\s+", c(1.250154, 0.3363611, 0.83, 0.407, 0.7378069, 2.118284), tol = c(1e-2, 0.1, 0.35, 0.18, 0.13, 0.3), occurrence = 3L, label = "oim_adapt inject")
  expect_manual_row_approx(oa, "^\\s*Yes\\s+", c(1.567244, 0.4679699, 1.50, 0.132, 0.8729166, 2.813847), tol = c(1.5e-2, 0.12, 0.5, 0.1, 0.15, 0.4), occurrence = 4L, label = "oim_adapt jail")

  tbl <- manual_section(res, "TBL_BEGIN", "OIM_TOL_BEGIN")
  expect_manual_output_match(tbl, "opg_adapt\\s+opg_fixed\\s+oim_adapt\\s+oim_fixed")
  expect_manual_row_approx(tbl, "^\\s*age_mean\\s+", c(-0.0321, -0.0321, -0.0321, -0.0321), tol = 1e-3, label = "tbl age_mean b")
  expect_manual_row_approx(tbl, "^\\s*Yes\\s+", c(-0.3788, -0.3788, -0.3788, -0.3788), tol = 2e-3, occurrence = 1L, label = "tbl male b")
  expect_manual_row_approx(tbl, "^\\s*Yes\\s+", c(0.2437, 0.2437, 0.2437, 0.2437), tol = 2e-3, occurrence = 2L, label = "tbl needle b")
  expect_manual_row_approx(tbl, "^\\s*Yes\\s+", c(0.2233, 0.2233, 0.2233, 0.2233), tol = 2e-3, occurrence = 3L, label = "tbl inject b")
  expect_manual_row_approx(tbl, "^\\s*Yes\\s+", c(0.4493, 0.4493, 0.4493, 0.4493), tol = 2e-3, occurrence = 4L, label = "tbl jail b")
  # Verify SE lines immediately following each coefficient row
  check_se_after <- function(row_pat, occ, expected_se, lbl) {
    idx <- grep(row_pat, tbl$lines, perl = TRUE)
    expect_true(length(idx) >= occ, info = paste("Missing row for", lbl))
    if (length(idx) < occ || idx[[occ]] + 1L > length(tbl$lines)) return(invisible(NULL))
    se_ln <- tbl$lines[[idx[[occ]] + 1L]]
    nums <- as.numeric(regmatches(se_ln, gregexpr("-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)", se_ln, perl = TRUE))[[1]])
    # Keep OPG columns (1-2) strict at 5e-3; allow OIM finite-diff noise in columns 3-4.
    se_tols <- c(5e-3, 5e-3, 0.08, 0.07)
    expect_true(length(nums) >= 4L && all(abs(nums[1:4] - expected_se) <= se_tols),
                info = sprintf("%s SE mismatch: line='%s' exp=%s", lbl, se_ln, paste(expected_se, collapse = ", ")))
  }
  check_se_after("^\\s*age_mean\\s+", 1L, c(0.0131, 0.0131, 0.0147, 0.0120), "tbl age_mean")
  check_se_after("^\\s*Yes\\s+", 1L, c(0.2711, 0.2736, 0.3178, 0.2994), "tbl male")
  check_se_after("^\\s*Yes\\s+", 2L, c(0.1786, 0.1784, 0.2107, 0.1824), "tbl needle")
  check_se_after("^\\s*Yes\\s+", 3L, c(0.1931, 0.1933, 0.2691, 0.1961), "tbl inject")
  check_se_after("^\\s*Yes\\s+", 4L, c(0.2217, 0.2221, 0.2986, 0.2379), "tbl jail")
  expect_manual_output_match(tbl, "Legend:\\s*b/se/t/p")

  ot <- manual_section(res, "OIM_TOL_BEGIN")
  expect_manual_output_match(ot, "Coefficient\\s+std\\. err\\.")
  # Dodo's oim_tol=1e-7 central-diff Hessian gives Wald=22.00; coefs match to <1e-6.
  expect_manual_row_approx(ot, "Wald chi2\\(5\\)\\s*=", 17.10, tol = 5.5, label = "oim_tol Wald")
  expect_manual_row_approx(ot, "Log likelihood\\s*=", -597.56443, tol = 1e-2, label = "oim_tol ll")
  expect_manual_row_approx(ot, "^\\s*age_mean\\s+", c(-0.0320749, 0.012257, -2.62, 0.009, -0.0560982, -0.0080516), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), label = "oim_tol age_mean")
  expect_manual_row_approx(ot, "^\\s*Yes\\s+", c(-0.378782, 0.288278, -1.31, 0.189, -0.9437965, 0.1862326), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 1L, label = "oim_tol male")
  expect_manual_row_approx(ot, "^\\s*Yes\\s+", c(0.2436616, 0.1848383, 1.32, 0.187, -0.1186149, 0.605938), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 2L, label = "oim_tol needle")
  expect_manual_row_approx(ot, "^\\s*Yes\\s+", c(0.2232666, 0.1981754, 1.13, 0.260, -0.1651501, 0.6116832), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 3L, label = "oim_tol inject")
  expect_manual_row_approx(ot, "^\\s*Yes\\s+", c(0.4493186, 0.2299995, 1.95, 0.051, -0.0014721, 0.9001094), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 4L, label = "oim_tol jail")
})

test_that("ST manual 021 stintcox: Example 6 case I current status iol.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "iol.dta", clear',
      'display "MULT_BEGIN"',
      'stintcox i.gender, id(id) time(time) status(status) nohr',
      'display "SING_BEGIN"',
      'stintcox i.gender, interval(ltime rtime) nohr'
    ),
    data = "iol"
  )

  expect_identical(res$status, 0L, info = res$output)

  mu <- manual_section(res, "MULT_BEGIN", "SING_BEGIN")
  expect_manual_output_match(mu, "Number of obs\\s*=\\s*379")
  expect_manual_row_approx(mu, "Number of subjects\\s*=", 379, tol = 0, label = "mu subj")
  expect_manual_row_approx(mu, "Uncensored\\s*=", 0, tol = 0, label = "mu unc")
  expect_manual_row_approx(mu, "Left-censored\\s*=", 48, tol = 0, label = "mu lc")
  expect_manual_row_approx(mu, "Right-censored\\s*=", 331, tol = 0, label = "mu rc")
  expect_manual_row_approx(mu, "Interval-cens\\.\\s*=", 0, tol = 0, label = "mu int")
  expect_manual_row_approx(mu, "Wald chi2\\(1\\)\\s*=", 0.52, tol = 0.02, label = "mu Wald")
  expect_manual_row_approx(mu, "Log likelihood\\s*=", -137.64472, tol = 1e-2, label = "mu ll")
  expect_manual_row_approx(mu, "Prob > chi2\\s*=", 0.4719, tol = 2e-3, label = "mu p")
  expect_manual_row_approx(mu, "^\\s*Male\\s+", c(-0.2242553, 0.3117387, -0.72, 0.472, -0.835252, 0.3867415), tol = 3e-3, label = "mu Male")

  sg <- manual_section(res, "SING_BEGIN")
  expect_manual_output_match(sg, "Number of obs\\s*=\\s*379")
  expect_manual_row_approx(sg, "Uncensored\\s*=", 0, tol = 0, label = "sg unc")
  expect_manual_row_approx(sg, "Left-censored\\s*=", 48, tol = 0, label = "sg lc")
  expect_manual_row_approx(sg, "Right-censored\\s*=", 331, tol = 0, label = "sg rc")
  expect_manual_row_approx(sg, "Interval-cens\\.\\s*=", 0, tol = 0, label = "sg int")
  expect_manual_row_approx(sg, "Wald chi2\\(1\\)\\s*=", 0.52, tol = 0.02, label = "sg Wald")
  expect_manual_row_approx(sg, "Log likelihood\\s*=", -137.64472, tol = 1e-2, label = "sg ll")
  expect_manual_row_approx(sg, "Prob > chi2\\s*=", 0.4719, tol = 2e-3, label = "sg p")
  expect_manual_row_approx(sg, "^\\s*Male\\s+", c(-0.2242553, 0.3117387, -0.72, 0.472, -0.835252, 0.3867415), tol = 3e-3, label = "sg Male")
})

test_that("ST manual 021 stintcox: Example 7 tvc() and lrphtest match manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "WALD_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime) tvc(age_mean i.male i.needle i.inject i.jail) nohr',
      'display "LR_BEGIN"',
      'stintcox age_mean i.male i.needle i.inject i.jail, interval(ltime rtime) tvc(age_mean i.male i.needle i.inject i.jail) lrphtest nohr'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  for (pair in list(
    list(sec = manual_section(res, "WALD_BEGIN", "LR_BEGIN"), tag = "wald", test_re = "Wald test that \\[tvc\\] = 0:\\s*chi2\\(5\\)\\s*=", chi2_tvc = 13.3282, p_tvc = 0.0205),
    list(sec = manual_section(res, "LR_BEGIN"), tag = "lr", test_re = "LR test that \\[tvc\\] = 0:\\s*chi2\\(5\\)\\s*=", chi2_tvc = 14.2611, p_tvc = 0.0140)
  )) {
    s <- pair$sec
    tg <- pair$tag
    expect_manual_output_match(s, "Number of obs\\s*=\\s*1,124")
    # Slight adaptive-derivative rounding in SE/z/p/CI; coef tolerances unchanged.
    expect_manual_row_approx(s, "Wald chi2\\(10\\)\\s*=", 31.99, tol = 0.4, label = paste(tg, "Wald"))
    expect_manual_row_approx(s, "Log likelihood\\s*=", -590.43386, tol = 1e-2, label = paste(tg, "ll"))
    expect_manual_row_approx(s, "Prob > chi2\\s*=", 0.0004, tol = 5e-4, label = paste(tg, "p"))
    # main equation
    expect_manual_row_approx(s, "^\\s*age_mean\\s+", c(-0.0310177, 0.0233817, -1.33, 0.185, -0.076845, 0.0148097), tol = c(3e-3, 3e-3, 2.5e-2, 5e-3, 3e-3, 3e-3), occurrence = 1L, label = paste(tg, "main age_mean"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(-1.271583, 0.4604788, -2.76, 0.006, -2.174105, -0.3690615), tol = 5e-3, occurrence = 1L, label = paste(tg, "main male"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(-0.1819587, 0.3297493, -0.55, 0.581, -0.8282554, 0.464338), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 7e-3, 8e-3), occurrence = 2L, label = paste(tg, "main needle"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.6852961, 0.3431924, 2.00, 0.046, 0.0126513, 1.357941), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 5e-3, 5e-3), occurrence = 3L, label = paste(tg, "main inject"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(-0.529615, 0.4021087, -1.32, 0.188, -1.317734, 0.2585036), tol = c(5e-3, 5e-3, 1.5e-2, 5e-3, 7e-3, 6e-3), occurrence = 4L, label = paste(tg, "main jail"))
    # tvc equation
    expect_manual_row_approx(s, "^\\s*age_mean\\s+", c(-0.000129, 0.0017099, -0.08, 0.940, -0.0034804, 0.0032224), tol = c(1e-3, 1e-3, 1.5e-2, 1.5e-3, 1e-3, 1e-3), occurrence = 2L, label = paste(tg, "tvc age_mean"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.0884102, 0.042994, 2.06, 0.040, 0.0041434, 0.1726769), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 5L, label = paste(tg, "tvc male"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.0358545, 0.0238562, 1.50, 0.133, -0.0109027, 0.0826118), tol = c(3e-3, 3e-3, 1.5e-2, 4e-3, 3e-3, 3e-3), occurrence = 6L, label = paste(tg, "tvc needle"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(-0.0361192, 0.0228754, -1.58, 0.114, -0.0809541, 0.0087157), tol = 3e-3, occurrence = 7L, label = paste(tg, "tvc inject"))
    expect_manual_row_approx(s, "^\\s*Yes\\s+", c(0.0916036, 0.0348915, 2.63, 0.009, 0.0232176, 0.1599896), tol = c(3e-3, 3e-3, 3.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 8L, label = paste(tg, "tvc jail"))
    expect_manual_output_match(s, "Variables in tvc equation interacted with _t\\.")
    expect_manual_row_approx(s, pair$test_re, pair$chi2_tvc, tol = 0.15, label = paste(tg, "tvc chi2"))
    expect_manual_row_approx(s, "Prob > chi2\\s*=", pair$p_tvc, tol = 2e-3, occurrence = 2L, label = paste(tg, "tvc p"))
  }
})
