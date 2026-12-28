# Stata 19 Adaptive Designs Reference Manual — gsdesign logrank
# https://www.stata.com/manuals/adaptgsdesignlogrank.pdf
#
# Examples 1-4: LAUNCH-inspired log-rank designs without censoring, with
# administrative censoring and withdrawal, with uniform accrual via simpson(),
# and a one-sided error-spending efficacy plus nonbinding Hwang-Shih-de Cani
# futility design.

logrank_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_TEST=" r(test)', prefix),
    sprintf('display "%s_EFFECT=" r(effect)', prefix),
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
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_HRATIO=" %%16.12g r(hratio)', prefix),
    sprintf('display "%s_DELTA=" %%16.12g r(delta)', prefix),
    sprintf('display "%s_PRE=" %%16.12g r(Pr_E)', prefix),
    sprintf('display "%s_PRW=" %%16.12g r(Pr_w)', prefix),
    sprintf('display "%s_S1=" %%16.12g r(s1)', prefix),
    sprintf('display "%s_S2=" %%16.12g r(s2)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_E_FIXED=" %%16.12g r(E_fixed)', prefix),
    sprintf('display "%s_EFRAC_FIXED=" %%16.12g r(Efrac_fixed)', prefix),
    sprintf('display "%s_E_MAX=" %%16.12g r(E_max)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    sprintf('display "%s_N1_MAX=" %%16.12g r(N1_max)', prefix),
    sprintf('display "%s_N2_MAX=" %%16.12g r(N2_max)', prefix),
    extras
  )
}

test_that("gsdesign logrank: example 1 O'Brien-Fleming efficacy without censoring", {
  res <- run_manual_example(logrank_tags(
    "gsdesign logrank, hratio(0.67) power(0.9) efficacy(obfleming) information(0.667 1) graphbounds",
    "E1"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for two-sample comparison of survivor functions")
  expect_manual_output_match(res, "^\\s*Log-rank test, Freedman method\\s*$")
  expect_manual_output_match(res, "H0: HR = 1 versus Ha: HR != 1")
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.6700\\s+\\(hazard ratio\\)")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.6700")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*1\\.0000")
  expect_manual_output_match(res, "H0\\s*=\\s*272\\.71")
  expect_manual_output_match(res, "Ha\\s*=\\s*220\\.55")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0155")
  expect_manual_output_match(res, "E fixed\\s*=\\s*270")
  expect_manual_output_match(res, "N fixed\\s*=\\s*270")
  expect_manual_output_match(res, "N max\\s*=\\s*274")
  expect_manual_output_match(res, "N1 max\\s*=\\s*137")
  expect_manual_output_match(res, "N2 max\\s*=\\s*137")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.67", "-2.4524", "2.4524", "0.0142", "183")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-2.0028", "2.0028", "0.0452", "274")))
  expect_identical(manual_tag(res, "E1_METHOD"), "logrank")
  expect_identical(manual_tag(res, "E1_TEST"), "Freedman")
  expect_identical(manual_tag(res, "E1_EFFECT"), "hratio")
  expect_identical(manual_tag(res, "E1_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "E1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1_POWER"), 0.9)
  expect_equal(manual_num(res, "E1_BETA"), 0.1)
  expect_equal(manual_num(res, "E1_DELTA"), 0.67)
  expect_equal(manual_num(res, "E1_HRATIO"), 0.67)
  expect_equal(manual_num(res, "E1_PRE"), 1)
  expect_equal(manual_num(res, "E1_NLOOKS"), 2)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_ONESIDED"), 0)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "two-sided")
  expect_equal(manual_num(res, "E1_ESS0"), 272.71, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 220.55, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.0155, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_E_FIXED"), 270)
  expect_equal(manual_num(res, "E1_EFRAC_FIXED"), 269.0923, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_E_MAX"), 274)
  expect_equal(manual_num(res, "E1_N_FIXED"), 270)
  expect_equal(manual_num(res, "E1_N_MAX"), 274)
  expect_equal(manual_num(res, "E1_N1_MAX"), 137)
  expect_equal(manual_num(res, "E1_N2_MAX"), 137)
  expect_equal(manual_num(res, "E1_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

test_that("gsdesign logrank: example 2 censoring and withdrawal", {
  res <- run_manual_example(logrank_tags(
    "gsdesign logrank 0.05, hratio(0.67) wdprob(0.1) power(0.9) efficacy(obfleming) information(0.667 1)",
    "E2"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "Censoring and withdrawal:")
  expect_manual_output_match(res, "s1\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "s2\\s*=\\s*0\\.1344")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.9078")
  expect_manual_output_match(res, "Pr_w\\s*=\\s*0\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*272\\.71")
  expect_manual_output_match(res, "Ha\\s*=\\s*220\\.55")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0155")
  expect_manual_output_match(res, "E fixed\\s*=\\s*270")
  expect_manual_output_match(res, "N fixed\\s*=\\s*330")
  expect_manual_output_match(res, "N max\\s*=\\s*336")
  expect_manual_output_match(res, "N1 max\\s*=\\s*168")
  expect_manual_output_match(res, "N2 max\\s*=\\s*168")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.67", "-2.4524", "2.4524", "0.0142", "183")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-2.0028", "2.0028", "0.0452", "274")))
  expect_equal(manual_num(res, "E2_S1"), 0.05)
  expect_equal(manual_num(res, "E2_S2"), 0.1344, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_PRE"), 0.9078, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_PRW"), 0.1)
  expect_equal(manual_num(res, "E2_ESS0"), 272.71, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 220.55, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0155, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_E_FIXED"), 270)
  expect_equal(manual_num(res, "E2_EFRAC_FIXED"), 269.0923, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_E_MAX"), 274)
  expect_equal(manual_num(res, "E2_N_FIXED"), 330)
  expect_equal(manual_num(res, "E2_N_MAX"), 336)
  expect_equal(manual_num(res, "E2_N1_MAX"), 168)
  expect_equal(manual_num(res, "E2_N2_MAX"), 168)
})

test_that("gsdesign logrank: example 3 uniform accrual with simpson()", {
  res <- run_manual_example(logrank_tags(
    "gsdesign logrank, hratio(0.67) simpson(0.2 0.1 .05) wdprob(0.1) power(0.9) efficacy(obfleming) information(0.667 1)",
    "E3"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "Censoring and withdrawal:")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.8350")
  expect_manual_output_match(res, "Pr_w\\s*=\\s*0\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*272\\.71")
  expect_manual_output_match(res, "Ha\\s*=\\s*220\\.55")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0155")
  expect_manual_output_match(res, "E fixed\\s*=\\s*270")
  expect_manual_output_match(res, "N fixed\\s*=\\s*360")
  expect_manual_output_match(res, "N max\\s*=\\s*364")
  expect_manual_output_match(res, "N1 max\\s*=\\s*182")
  expect_manual_output_match(res, "N2 max\\s*=\\s*182")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.67", "-2.4524", "2.4524", "0.0142", "183")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-2.0028", "2.0028", "0.0452", "274")))
  expect_equal(manual_num(res, "E3_PRE"), 0.8350, tolerance = 5e-5)
  expect_equal(manual_num(res, "E3_PRW"), 0.1)
  expect_equal(manual_num(res, "E3_ESS0"), 272.71, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 220.55, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0155, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_E_FIXED"), 270)
  expect_equal(manual_num(res, "E3_EFRAC_FIXED"), 269.0923, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_E_MAX"), 274)
  expect_equal(manual_num(res, "E3_N_FIXED"), 360)
  expect_equal(manual_num(res, "E3_N_MAX"), 364)
  expect_equal(manual_num(res, "E3_N1_MAX"), 182)
  expect_equal(manual_num(res, "E3_N2_MAX"), 182)
})

test_that("gsdesign logrank: example 4 one-sided error-spending efficacy and futility bounds", {
  res <- run_manual_example(logrank_tags(
    "gsdesign logrank, hratio(0.67) simpson(0.2 0.1 0.05) wdprob(0.1) onesided power(0.9) alpha(0.025) efficacy(errobfleming) futility(hsdecani(-4)) information(0.5 0.667 1) graphbounds",
    "E4"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log-rank test, Freedman method")
  expect_manual_output_match(res, "H0: HR = 1 versus Ha: HR < 1")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -4\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(lower one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.6700\\s+\\(hazard ratio\\)")
  expect_manual_output_match(res, "hratio\\s*=\\s*0\\.6700")
  expect_manual_output_match(res, "Pr_E\\s*=\\s*0\\.8350")
  expect_manual_output_match(res, "Pr_w\\s*=\\s*0\\.1000")
  expect_manual_output_match(res, "H0\\s*=\\s*183\\.14")
  expect_manual_output_match(res, "Ha\\s*=\\s*211\\.81")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0306")
  expect_manual_output_match(res, "E fixed\\s*=\\s*270")
  expect_manual_output_match(res, "N fixed\\s*=\\s*360")
  expect_manual_output_match(res, "N max\\s*=\\s*370")
  expect_manual_output_match(res, "N1 max\\s*=\\s*185")
  expect_manual_output_match(res, "N2 max\\s*=\\s*185")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*-1\\.9600")
  rows <- list(
    c("0.50", "-2.9626", "0.0015", "-0.0672", "0.4732", "139"),
    c("0.67", "-2.5374", "0.0056", "-0.6491", "0.2581", "185"),
    c("1.00", "-1.9945", "0.0230", "-1.9945", "0.0230", "278")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_identical(manual_tag(res, "E4_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E4_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E4_FUTPARAM"), -4)
  expect_equal(manual_num(res, "E4_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E4_DIRECTION"), "lower")
  expect_equal(manual_num(res, "E4_NLOOKS"), 3)
  expect_equal(manual_num(res, "E4_STOP"), 2)
  expect_equal(manual_num(res, "E4_BINDING"), 0)
  expect_equal(manual_num(res, "E4_PRE"), 0.8350, tolerance = 5e-5)
  expect_equal(manual_num(res, "E4_ESS0"), 183.14, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_ESS1"), 211.81, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_INFO_RATIO"), 1.0306, tolerance = 5e-4)
  expect_equal(manual_num(res, "E4_E_FIXED"), 270)
  expect_equal(manual_num(res, "E4_EFRAC_FIXED"), 269.0923, tolerance = 0.01)
  expect_equal(manual_num(res, "E4_E_MAX"), 278)
  expect_equal(manual_num(res, "E4_N_FIXED"), 360)
  expect_equal(manual_num(res, "E4_N_MAX"), 370)
  expect_equal(manual_num(res, "E4_N1_MAX"), 185)
  expect_equal(manual_num(res, "E4_N2_MAX"), 185)
  expect_equal(manual_num(res, "E4_Z_FIXED"), -1.959964, tolerance = 5e-4)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign logrank oracle: examples 1-3 fixed events, bounds, censoring, accrual, and rounded-look ESS", {
  hr <- 0.67
  Efix <- (qnorm(0.975) + qnorm(0.9))^2 * (1 + hr)^2 / (1 - hr)^2
  expect_equal(Efix, 269.0923, tolerance = 0.01)
  expect_equal(ceiling(Efix), 270)

  t2 <- c(0.667, 1)
  o <- manual_classical_efficacy(t2, 0, 0.05, 0.9, two_sided = TRUE)
  expect_equal(o$bounds, c(2.4524, 2.0028), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.0155, tolerance = 5e-4)
  expect_equal(2 * ceiling(Efix / 2), 270)
  expect_equal(2 * ceiling(Efix * o$info_ratio / 2), 274)

  # Example 2: s2 = s1^HR, Pr_E = 1 - average survival, withdrawal reduces effective N.
  s1 <- 0.05
  s2 <- s1^hr
  expect_equal(s2, 0.1344, tolerance = 5e-5)
  prE2 <- 1 - (s1 + s2) / 2
  expect_equal(prE2, 0.9078, tolerance = 5e-5)
  expect_equal(2 * ceiling(Efix / (prE2 * 0.9) / 2), 330)
  expect_equal(2 * ceiling(Efix * o$info_ratio / (prE2 * 0.9) / 2), 336)

  # Example 3: Simpson average of survival over uniform accrual at 24, 36, 48 months.
  ctrl <- c(0.2, 0.1, 0.05)
  simpson_avg <- function(x) (x[1] + 4 * x[2] + x[3]) / 6
  prE3 <- 1 - (simpson_avg(ctrl) + simpson_avg(ctrl^hr)) / 2
  expect_equal(prE3, 0.8350, tolerance = 5e-5)
  expect_equal(2 * ceiling(Efix / (prE3 * 0.9) / 2), 360)
  expect_equal(2 * ceiling(Efix * o$info_ratio / (prE3 * 0.9) / 2), 364)

  # Expected events from rounded look-by-look events and attained fractions.
  Ek <- c(183, 274)
  tk <- Ek / Ek[2]
  p0 <- manual_gs_probs(tk, -o$eff, o$eff, ignore_futility = TRUE, mu = 0)
  p1 <- manual_gs_probs(tk, -o$eff, o$eff, ignore_futility = TRUE, mu = sqrt(o$F * Ek[2] / Efix))
  expect_equal(manual_expected_sample_size(Ek, p0$eff), 272.71, tolerance = 0.01)
  expect_equal(manual_expected_sample_size(Ek, p1$eff), 220.55, tolerance = 0.01)
})

test_that("gsdesign logrank oracle: example 4 error-spending design solved independently", {
  t3 <- c(0.5, 0.667, 1)
  d <- manual_es_design(t3, eff_kind = "obfleming", fut_kind = "hsdecani",
                        alpha = 0.025, power = 0.9, two_sided = FALSE,
                        binding = FALSE, fut_gamma = -4)
  # Lower one-sided critical values are the negatives of the upper bounds.
  expect_equal(-d$eff, c(-2.9626, -2.5374, -1.9945), tolerance = 5e-4)
  expect_equal(-d$fut, c(-0.0672, -0.6491, -1.9945), tolerance = 5e-4)
  expect_equal(d$info_ratio, 1.0306, tolerance = 5e-4)
})
