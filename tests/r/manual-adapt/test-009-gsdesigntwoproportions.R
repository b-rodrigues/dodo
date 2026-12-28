# Stata 19 Adaptive Designs Reference Manual — gsdesign twoproportions
# https://www.stata.com/manuals/adaptgsdesigntwoproportions.pdf
#
# Examples 1-3: DECREASE-inspired two-sample proportions designs with Pearson
# chi-squared sample sizes, O'Brien-Fleming efficacy at 38% information,
# continuity correction with rrisk(), and Wang-Tsiatis efficacy plus
# nonbinding O'Brien-Fleming futility at three looks.

twoprop_tags <- function(command, prefix, extras = character()) {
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
    sprintf('display "%s_CONTINUITY=" %%16.12g r(continuity)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_EFFPARAM=" %%16.12g r(effparam)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_DELTA=" %%16.12g r(delta)', prefix),
    sprintf('display "%s_P1=" %%16.12g r(p1)', prefix),
    sprintf('display "%s_P2=" %%16.12g r(p2)', prefix),
    sprintf('display "%s_RRISK=" %%16.12g r(rrisk)', prefix),
    sprintf('display "%s_NRATIO=" %%16.12g r(nratio)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    sprintf('display "%s_N1_MAX=" %%16.12g r(N1_max)', prefix),
    sprintf('display "%s_N2_MAX=" %%16.12g r(N2_max)', prefix),
    extras
  )
}

test_that("gsdesign twoproportions: example 1 O'Brien-Fleming efficacy for DECREASE", {
  res <- run_manual_example(twoprop_tags(
    "gsdesign twoproportions 0.3 0.15, efficacy(obfleming) information(0.38 1) graphbounds",
    "E1"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample proportions test")
  expect_manual_output_match(res, "Pearson.*chi-squared test")
  expect_manual_output_match(res, "H0: p2 = p1 versus Ha: p2 != p1")
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*-0\\.1500\\s+\\(difference\\)")
  expect_manual_output_match(res, "p1\\s*=\\s*0\\.3000")
  expect_manual_output_match(res, "p2\\s*=\\s*0\\.1500")
  expect_manual_output_match(res, "H0\\s*=\\s*241\\.78")
  expect_manual_output_match(res, "Ha\\s*=\\s*231\\.11")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0024")
  expect_manual_output_match(res, "N fixed\\s*=\\s*242")
  expect_manual_output_match(res, "N max\\s*=\\s*242")
  expect_manual_output_match(res, "N1 max\\s*=\\s*121")
  expect_manual_output_match(res, "N2 max\\s*=\\s*121")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.38", "-3.1878", "3.1878", "0.0014", "46", "46", "92")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9651", "1.9651", "0.0494", "121", "121", "242")))
  expect_identical(manual_tag(res, "E1_METHOD"), "twoproportions")
  expect_identical(manual_tag(res, "E1_TEST"), "chi2")
  expect_identical(manual_tag(res, "E1_EFFECT"), "diff")
  expect_identical(manual_tag(res, "E1_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "E1_CONTINUITY"), 0)
  expect_equal(manual_num(res, "E1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1_POWER"), 0.8)
  expect_equal(manual_num(res, "E1_BETA"), 0.2)
  expect_equal(manual_num(res, "E1_DELTA"), -0.15)
  expect_equal(manual_num(res, "E1_P1"), 0.3)
  expect_equal(manual_num(res, "E1_P2"), 0.15)
  expect_equal(manual_num(res, "E1_NLOOKS"), 2)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_ONESIDED"), 0)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "two-sided")
  expect_equal(manual_num(res, "E1_ESS0"), 241.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 231.11, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.0024, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_N_FIXED"), 242)
  expect_equal(manual_num(res, "E1_N_MAX"), 242)
  expect_equal(manual_num(res, "E1_N1_MAX"), 121)
  expect_equal(manual_num(res, "E1_N2_MAX"), 121)
})

test_that("gsdesign twoproportions: example 2 continuity correction with relative risk", {
  res <- run_manual_example(twoprop_tags(
    "gsdesign twoproportions 0.3, rrisk(0.5) continuity efficacy(obfleming) information(0.38 1)",
    "E2"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Pearson.*chi-squared test")
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.5000\\s+\\(relative risk\\)")
  expect_manual_output_match(res, "p1\\s*=\\s*0\\.3000")
  expect_manual_output_match(res, "p2\\s*=\\s*0\\.1500")
  expect_manual_output_match(res, "rrisk\\s*=\\s*0\\.5000")
  expect_manual_output_match(res, "H0\\s*=\\s*267\\.76")
  expect_manual_output_match(res, "Ha\\s*=\\s*255\\.93")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0024")
  expect_manual_output_match(res, "N fixed\\s*=\\s*268")
  expect_manual_output_match(res, "N max\\s*=\\s*268")
  expect_manual_output_match(res, "N1 max\\s*=\\s*134")
  expect_manual_output_match(res, "N2 max\\s*=\\s*134")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.38", "-3.1878", "3.1878", "0.0014", "51", "51", "102")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "-1.9651", "1.9651", "0.0494", "134", "134", "268")))
  expect_equal(manual_num(res, "E2_CONTINUITY"), 1)
  expect_identical(manual_tag(res, "E2_EFFECT"), "rrisk")
  expect_equal(manual_num(res, "E2_RRISK"), 0.5)
  expect_equal(manual_num(res, "E2_DELTA"), 0.5)
  expect_equal(manual_num(res, "E2_P1"), 0.3)
  expect_equal(manual_num(res, "E2_P2"), 0.15)
  expect_equal(manual_num(res, "E2_ESS0"), 267.76, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 255.93, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0024, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_N_FIXED"), 268)
  expect_equal(manual_num(res, "E2_N_MAX"), 268)
  expect_equal(manual_num(res, "E2_N1_MAX"), 134)
  expect_equal(manual_num(res, "E2_N2_MAX"), 134)
})

test_that("gsdesign twoproportions: example 3 Wang-Tsiatis efficacy and O'Brien-Fleming futility", {
  res <- run_manual_example(twoprop_tags(
    "gsdesign twoproportions 0.3, rrisk(0.5) continuity efficacy(wtsiatis(0.25)) futility(obfleming) information(0.38 0.7 1) graphbounds",
    "E3"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Pearson.*chi-squared test")
  expect_manual_output_match(res, "H0: p2 = p1 versus Ha: p2 != p1")
  expect_manual_output_match(res, "Efficacy:\\s*Wang.*Tsiatis,\\s*Delta = 0\\.2500")
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*nonbinding")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.5000\\s+\\(relative risk\\)")
  expect_manual_output_match(res, "p1\\s*=\\s*0\\.3000")
  expect_manual_output_match(res, "p2\\s*=\\s*0\\.1500")
  expect_manual_output_match(res, "rrisk\\s*=\\s*0\\.5000")
  expect_manual_output_match(res, "H0\\s*=\\s*212\\.07")
  expect_manual_output_match(res, "Ha\\s*=\\s*234\\.64")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1915")
  expect_manual_output_match(res, "N fixed\\s*=\\s*268")
  expect_manual_output_match(res, "N max\\s*=\\s*320")
  expect_manual_output_match(res, "N1 max\\s*=\\s*160")
  expect_manual_output_match(res, "N2 max\\s*=\\s*160")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  rows <- list(
    c("0.38", "-2.6622", "2.6622", "0.0078", "-0.3150", "0.3150", "0.7528"),
    c("0.70", "-2.2851", "2.2851", "0.0223", "-1.4017", "1.4017", "0.1610"),
    c("1.00", "-2.0902", "2.0902", "0.0366", "-2.0902", "2.0902", "0.0366")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_manual_output_match(res, manual_gs_row_regex(1, c("61", "61", "122")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("112", "112", "224")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("160", "160", "320")))
  expect_identical(manual_tag(res, "E3_EFFBND"), "wtsiatis")
  expect_equal(manual_num(res, "E3_EFFPARAM"), 0.25)
  expect_identical(manual_tag(res, "E3_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E3_CONTINUITY"), 1)
  expect_equal(manual_num(res, "E3_NLOOKS"), 3)
  expect_equal(manual_num(res, "E3_STOP"), 2)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_equal(manual_num(res, "E3_ESS0"), 212.07, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 234.64, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.1915, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_N_FIXED"), 268)
  expect_equal(manual_num(res, "E3_N_MAX"), 320)
  expect_equal(manual_num(res, "E3_N1_MAX"), 160)
  expect_equal(manual_num(res, "E3_N2_MAX"), 160)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign twoproportions oracle: example 1 chi-squared sample size and OBF bounds", {
  p1 <- 0.3
  p2 <- 0.15
  pbar <- (p1 + p2) / 2
  n_arm <- (qnorm(0.975) * sqrt(2 * pbar * (1 - pbar)) +
              qnorm(0.8) * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
  expect_equal(n_arm, 120.4719, tolerance = 0.01)
  expect_equal(2 * ceiling(n_arm), 242)

  o <- manual_classical_efficacy(c(0.38, 1), 0, 0.05, 0.8, two_sided = TRUE)
  expect_equal(o$bounds, c(3.1878, 1.9651), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.0024, tolerance = 5e-4)
})

test_that("gsdesign twoproportions oracle: example 2 exact Casagrande-Pike-Smith continuity correction", {
  p1 <- 0.3
  p2 <- 0.15
  pbar <- (p1 + p2) / 2
  n_arm <- (qnorm(0.975) * sqrt(2 * pbar * (1 - pbar)) +
              qnorm(0.8) * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
  n_corrected <- (n_arm / 4) * (1 + sqrt(1 + 4 / (n_arm * abs(p1 - p2))))^2
  expect_equal(n_corrected, 133.472, tolerance = 0.01)
  expect_equal(2 * ceiling(n_corrected), 268)
})

test_that("gsdesign twoproportions oracle: example 3 Wang-Tsiatis efficacy and OBF futility solved independently", {
  t3 <- c(0.38, 0.7, 1)
  d <- manual_classical_design(t3, delta_e = 0.25, delta_f = 0,
                               alpha = 0.05, power = 0.8,
                               two_sided = TRUE, binding = FALSE)
  expect_equal(d$info_ratio, 1.1915, tolerance = 5e-4)
  expect_equal(d$eff, c(2.6622, 2.2851, 2.0902), tolerance = 5e-4)
  expect_equal(d$fut, c(0.3150, 1.4017, 2.0902), tolerance = 5e-4)
})
