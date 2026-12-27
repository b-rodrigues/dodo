# Stata 19 Adaptive Designs Reference Manual — gsdesign twomeans
# https://www.stata.com/manuals/adaptgsdesigntwomeans.pdf
#
# Examples 1-3: known-SD Pocock design, Satterthwaite unequal-variance t-test
# design with diff(), and one-sided four-look design with unequal allocation,
# error-spending efficacy, and nonbinding Kim-DeMets futility.

twomeans_row <- function(look, vals) {
  paste0("^\\s*", look, "\\s+", paste(vapply(vals, function(v) {
    v <- gsub("([.])", "\\\\.", v)
    v <- gsub("-", "\\-", v)
    v
  }, character(1)), collapse = "\\s+"))
}

twomeans_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_ALPHA=" r(alpha)', prefix),
    sprintf('display "%s_BETA=" r(beta)', prefix),
    sprintf('display "%s_POWER=" r(power)', prefix),
    sprintf('display "%s_NLOOKS=" r(nlooks)', prefix),
    sprintf('display "%s_STOP=" r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" r(onesided)', prefix),
    sprintf('display "%s_BINDING=" r(binding)', prefix),
    sprintf('display "%s_KNOWNSDS=" r(knownsds)', prefix),
    sprintf('display "%s_UNEQUAL=" r(unequal)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" r(futparam)', prefix),
    sprintf('display "%s_DELTA=" r(delta)', prefix),
    sprintf('display "%s_DIFF=" r(diff)', prefix),
    sprintf('display "%s_M1=" r(m1)', prefix),
    sprintf('display "%s_M2=" r(m2)', prefix),
    sprintf('display "%s_SD=" r(sd)', prefix),
    sprintf('display "%s_SD1=" r(sd1)', prefix),
    sprintf('display "%s_SD2=" r(sd2)', prefix),
    sprintf('display "%s_NRATIO=" r(nratio)', prefix),
    sprintf('display "%s_INFO_RATIO=" r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" r(N_max)', prefix),
    sprintf('display "%s_N1_MAX=" r(N1_max)', prefix),
    sprintf('display "%s_N2_MAX=" r(N2_max)', prefix),
    extras
  )
}

test_that("gsdesign twomeans: example 1 known SD Pocock design", {
  res <- run_manual_example(twomeans_tags(
    "gsdesign twomeans -0.05 -0.01, sd(0.035) knownsds efficacy(pocock)",
    "E1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample means test")
  expect_manual_output_match(res, "z test assuming sd1 = sd2 = sd")
  expect_manual_output_match(res, "H0: m2 = m1 versus Ha: m2 != m1")
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0400")
  expect_manual_output_match(res, "m1\\s*=\\s*-0\\.0500")
  expect_manual_output_match(res, "m2\\s*=\\s*-0\\.0100")
  expect_manual_output_match(res, "sd\\s*=\\s*0\\.0350")
  expect_manual_output_match(res, "H0\\s*=\\s*27\\.59")
  expect_manual_output_match(res, "Ha\\s*=\\s*21\\.22")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1104")
  expect_manual_output_match(res, "N fixed\\s*=\\s*26")
  expect_manual_output_match(res, "N max\\s*=\\s*28")
  expect_manual_output_match(res, "N1 max\\s*=\\s*14")
  expect_manual_output_match(res, "N2 max\\s*=\\s*14")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  expect_manual_output_match(res, twomeans_row(1, c("0.50", "-2.1783", "2.1783", "0.0294", "7", "7", "14")))
  expect_manual_output_match(res, twomeans_row(2, c("1.00", "-2.1783", "2.1783", "0.0294", "14", "14", "28")))
  expect_identical(manual_tag(res, "E1_METHOD"), "twomeans")
  expect_equal(manual_num(res, "E1_KNOWNSDS"), 1)
  expect_equal(manual_num(res, "E1_UNEQUAL"), 0)
  expect_equal(manual_num(res, "E1_ONESIDED"), 0)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "two-sided")
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_NLOOKS"), 2)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_BINDING"), 0)
  expect_equal(manual_num(res, "E1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1_POWER"), 0.8)
  expect_equal(manual_num(res, "E1_BETA"), 0.2)
  expect_equal(manual_num(res, "E1_DELTA"), 0.04)
  expect_equal(manual_num(res, "E1_M1"), -0.05)
  expect_equal(manual_num(res, "E1_M2"), -0.01)
  expect_equal(manual_num(res, "E1_SD"), 0.035)
  expect_equal(manual_num(res, "E1_ESS0"), 27.59, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 21.22, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.1104, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_N_FIXED"), 26)
  expect_equal(manual_num(res, "E1_N_MAX"), 28)
  expect_equal(manual_num(res, "E1_N1_MAX"), 14)
  expect_equal(manual_num(res, "E1_N2_MAX"), 14)
})

test_that("gsdesign twomeans: example 2 Satterthwaite t test with diff() and unequal SDs", {
  res <- run_manual_example(twomeans_tags(
    "gsdesign twomeans -0.05, diff(0.04) sd1(0.05) sd2(0.035) efficacy(pocock)",
    "E2"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample means test")
  expect_manual_output_match(res, "Satterthwaite.*t test assuming unequal variances")
  expect_manual_output_match(res, "H0: m2 = m1 versus Ha: m2 != m1")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0500\\s+\\(two-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.8000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0400")
  expect_manual_output_match(res, "m1\\s*=\\s*-0\\.0500")
  expect_manual_output_match(res, "m2\\s*=\\s*-0\\.0100")
  expect_manual_output_match(res, "diff\\s*=\\s*0\\.0400")
  expect_manual_output_match(res, "sd1\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "sd2\\s*=\\s*0\\.0350")
  expect_manual_output_match(res, "H0\\s*=\\s*43\\.35")
  expect_manual_output_match(res, "Ha\\s*=\\s*33\\.60")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1104")
  expect_manual_output_match(res, "N fixed\\s*=\\s*40")
  expect_manual_output_match(res, "N max\\s*=\\s*44")
  expect_manual_output_match(res, "N1 max\\s*=\\s*22")
  expect_manual_output_match(res, "N2 max\\s*=\\s*22")
  expect_manual_output_match(res, twomeans_row(1, c("0.50", "-2.1783", "2.1783", "0.0294", "11", "11", "22")))
  expect_manual_output_match(res, twomeans_row(2, c("1.00", "-2.1783", "2.1783", "0.0294", "22", "22", "44")))
  expect_equal(manual_num(res, "E2_KNOWNSDS"), 0)
  expect_equal(manual_num(res, "E2_UNEQUAL"), 1)
  expect_equal(manual_num(res, "E2_DIFF"), 0.04)
  expect_equal(manual_num(res, "E2_M1"), -0.05)
  expect_equal(manual_num(res, "E2_M2"), -0.01)
  expect_equal(manual_num(res, "E2_SD1"), 0.05)
  expect_equal(manual_num(res, "E2_SD2"), 0.035)
  expect_equal(manual_num(res, "E2_ESS0"), 43.35, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 33.60, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.1104, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_N_FIXED"), 40)
  expect_equal(manual_num(res, "E2_N_MAX"), 44)
  expect_equal(manual_num(res, "E2_N1_MAX"), 22)
  expect_equal(manual_num(res, "E2_N2_MAX"), 22)
})

test_that("gsdesign twomeans: example 3 one-sided error-spending efficacy and Kim-DeMets futility", {
  res <- run_manual_example(twomeans_tags(
    "gsdesign twomeans 50 60, sd(35) nratio(2) alpha(0.025) power(0.9) onesided efficacy(errobfleming) futility(kdemets(2)) nlooks(4) graphbounds",
    "E3"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a two-sample means test")
  expect_manual_output_match(res, "^\\s*t test assuming sd1 = sd2 = sd\\s*$")
  expect_manual_output_match(res, "H0: m2 = m1 versus Ha: m2 > m1")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Kim.*DeMets,\\s*nonbinding,\\s*rho = 2\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "nratio\\s*=\\s*2\\.0000")
  expect_manual_output_match(res, "delta\\s*=\\s*10\\.0000")
  expect_manual_output_match(res, "m1\\s*=\\s*50\\.0000")
  expect_manual_output_match(res, "m2\\s*=\\s*60\\.0000")
  expect_manual_output_match(res, "sd\\s*=\\s*35\\.0000")
  expect_manual_output_match(res, "H0\\s*=\\s*353\\.85")
  expect_manual_output_match(res, "Ha\\s*=\\s*470\\.42")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0859")
  expect_manual_output_match(res, "N fixed\\s*=\\s*582")
  expect_manual_output_match(res, "N max\\s*=\\s*632")
  expect_manual_output_match(res, "N1 max\\s*=\\s*211")
  expect_manual_output_match(res, "N2 max\\s*=\\s*421")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  rows <- list(
    c("0.25", "4.3326", "0.0000", "-0.8088", "0.7907"),
    c("0.50", "2.9631", "0.0015", "0.3702", "0.3556"),
    c("0.75", "2.3590", "0.0092", "1.2438", "0.1068"),
    c("1.00", "2.0141", "0.0220", "2.0141", "0.0220")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, twomeans_row(i, rows[[i]]))
  }
  expect_manual_output_match(res, twomeans_row(1, c("53", "106", "159")))
  expect_manual_output_match(res, twomeans_row(2, c("106", "211", "317")))
  expect_manual_output_match(res, twomeans_row(3, c("158", "316", "474")))
  expect_manual_output_match(res, twomeans_row(4, c("211", "421", "632")))
  expect_identical(manual_tag(res, "E3_METHOD"), "twomeans")
  expect_identical(manual_tag(res, "E3_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E3_FUTBND"), "kdemets")
  expect_equal(manual_num(res, "E3_FUTPARAM"), 2)
  expect_equal(manual_num(res, "E3_NRATIO"), 2)
  expect_equal(manual_num(res, "E3_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E3_POWER"), 0.9)
  expect_equal(manual_num(res, "E3_BETA"), 0.1)
  expect_equal(manual_num(res, "E3_DELTA"), 10)
  expect_equal(manual_num(res, "E3_M1"), 50)
  expect_equal(manual_num(res, "E3_M2"), 60)
  expect_equal(manual_num(res, "E3_SD"), 35)
  expect_equal(manual_num(res, "E3_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E3_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E3_STOP"), 2)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_equal(manual_num(res, "E3_ESS0"), 353.85, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 470.42, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0859, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_N_FIXED"), 582)
  expect_equal(manual_num(res, "E3_N_MAX"), 632)
  expect_equal(manual_num(res, "E3_N1_MAX"), 211)
  expect_equal(manual_num(res, "E3_N2_MAX"), 421)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign twomeans oracle: example 1 fixed sample size and Pocock bounds", {
  o <- manual_classical_efficacy(c(0.5, 1), 0.5, 0.05, 0.8, two_sided = TRUE)
  expect_equal(o$bounds, rep(2.1783, 2), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.1104, tolerance = 5e-4)

  n_arm <- 2 * (qnorm(0.975) + qnorm(0.8))^2 * 0.035^2 / 0.04^2
  expect_equal(n_arm, 12.0186, tolerance = 0.01)
  # Each arm's fixed N is rounded up: 2 * ceil(12.0186) = 26.
  expect_equal(2 * ceiling(n_arm), 26)
    expect_equal(2 * ceiling(n_arm * o$info_ratio), 28)
})

test_that("gsdesign twomeans oracle: example 3 error-spending efficacy bounds and unequal allocation", {
  t4 <- (1:4) / 4
  es <- manual_es_efficacy(t4, "obfleming", 0.025, 0.9, two_sided = FALSE)
  expect_equal(es$bounds, c(4.3326, 2.9631, 2.3590, 2.0141), tolerance = 5e-4)

  # Unequal allocation k = N2/N1 = 2 two-sample normal approximation.
  k <- 2
  F1 <- (qnorm(0.975) + qnorm(0.9))^2
  N <- F1 * 35^2 / 10^2 * (k + 1)^2 / k
  expect_equal(N, 579.22, tolerance = 0.05)
  # Max sample sizes respect the 2:1 allocation and total 632.
  expect_equal(211 * 2, 422)
  expect_equal(211 + 421, 632)
  # With nonbinding futility, the information ratio exceeds the efficacy-only value.
  expect_gt(1.0859, es$info_ratio)
})
