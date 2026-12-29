# Stata 19 Adaptive Designs Reference Manual — gsdesign oneproportion
# https://www.stata.com/manuals/adaptgsdesignoneproportion.pdf
#
# Examples 1-3: one-sided score-test designs with Pocock efficacy, error-spending
# O'Brien-Fleming efficacy plus Hwang-Shih-de Cani futility at uneven looks, and
# futility-only stopping with the final efficacy bound at the fixed critical value.

oneprop_tags <- function(command, prefix, extras = character()) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_METHOD=" r(method)', prefix),
    sprintf('display "%s_TEST=" r(test)', prefix),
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
    sprintf('display "%s_FUTBND=" r(futbnd)', prefix),
    sprintf('display "%s_FUTPARAM=" %%16.12g r(futparam)', prefix),
    sprintf('display "%s_DELTA=" %%16.12g r(delta)', prefix),
    sprintf('display "%s_DIFF=" %%16.12g r(diff)', prefix),
    sprintf('display "%s_P0=" %%16.12g r(p0)', prefix),
    sprintf('display "%s_PA=" %%16.12g r(pa)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix),
    sprintf('display "%s_ESS0=" %%16.12g r(ESS0)', prefix),
    sprintf('display "%s_ESS1=" %%16.12g r(ESS1)', prefix),
    sprintf('display "%s_N_FIXED=" %%16.12g r(N_fixed)', prefix),
    sprintf('display "%s_N_MAX=" %%16.12g r(N_max)', prefix),
    extras
  )
}

test_that("gsdesign oneproportion: example 1 score test with Pocock efficacy", {
  res <- run_manual_example(oneprop_tags(
    "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided efficacy(pocock)",
    "E1"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group sequential design for a one-sample proportion test")
  expect_manual_output_match(res, "^\\s*Score z test\\s*$")
  expect_manual_output_match(res, "H0: p = p0 versus Ha: p > p0")
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0610")
  expect_manual_output_match(res, "p0\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "pa\\s*=\\s*0\\.1110")
  expect_manual_output_match(res, "H0\\s*=\\s*202\\.50")
  expect_manual_output_match(res, "Ha\\s*=\\s*143\\.78")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1001")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*204")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "2.1783", "0.0147", "102")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("1.00", "2.1783", "0.0147", "204")))
  expect_identical(manual_tag(res, "E1_METHOD"), "oneproportion")
  expect_identical(manual_tag(res, "E1_TEST"), "score")
  expect_equal(manual_num(res, "E1_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E1_POWER"), 0.9)
  expect_equal(manual_num(res, "E1_BETA"), 0.1)
  expect_equal(manual_num(res, "E1_DELTA"), 0.061)
  expect_equal(manual_num(res, "E1_P0"), 0.05)
  expect_equal(manual_num(res, "E1_PA"), 0.111)
  expect_equal(manual_num(res, "E1_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "upper")
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_NLOOKS"), 2)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_BINDING"), 0)
  expect_equal(manual_num(res, "E1_CONTINUITY"), 0)
  expect_equal(manual_num(res, "E1_ESS0"), 202.50, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_ESS1"), 143.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.1001, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_N_FIXED"), 186)
  expect_equal(manual_num(res, "E1_N_MAX"), 204)
  expect_equal(manual_num(res, "E1_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

test_that("gsdesign oneproportion: example 2 error-spending efficacy and futility at uneven looks", {
  res <- run_manual_example(oneprop_tags(
    "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided efficacy(errobfleming) futility(hsdecani(-3)) information(50 75 90 100) graphbounds",
    "E2"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Score z test")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -3\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "delta\\s*=\\s*0\\.0610")
  expect_manual_output_match(res, "p0\\s*=\\s*0\\.0500")
  expect_manual_output_match(res, "pa\\s*=\\s*0\\.1110")
  expect_manual_output_match(res, "H0\\s*=\\s*124\\.28")
  expect_manual_output_match(res, "Ha\\s*=\\s*147\\.09")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0852")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*201")
  rows <- list(
    c("0.50", "2.9626", "0.0015", "0.2963", "0.3835", "101"),
    c("0.75", "2.3590", "0.0092", "1.1477", "0.1255", "151"),
    c("0.90", "2.1649", "0.0152", "1.6551", "0.0490", "181"),
    c("1.00", "2.0731", "0.0191", "2.0731", "0.0191", "201")
  )
  for (i in seq_along(rows)) {
    expect_manual_output_match(res, manual_gs_row_regex(i, rows[[i]]))
  }
  expect_identical(manual_tag(res, "E2_EFFBND"), "errobfleming")
  expect_identical(manual_tag(res, "E2_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E2_FUTPARAM"), -3)
  expect_equal(manual_num(res, "E2_NLOOKS"), 4)
  expect_equal(manual_num(res, "E2_STOP"), 2)
  expect_equal(manual_num(res, "E2_BINDING"), 0)
  expect_equal(manual_num(res, "E2_ESS0"), 124.28, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_ESS1"), 147.09, tolerance = 0.01)
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0852, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_N_FIXED"), 186)
  expect_equal(manual_num(res, "E2_N_MAX"), 201)
})

test_that("gsdesign oneproportion: example 3 futility-only stopping and aspent_nofstop matrix", {
  res <- run_manual_example(oneprop_tags(
    "gsdesign oneproportion 0.05 0.111, alpha(0.025) power(0.9) onesided futility(hsdecani(-3)) information(50 75 90 100) graphbounds",
    "E3",
    c(
      # Literal format(%50.3g) from Stata 19 adaptgsdesignoneproportion.pdf Example 3.
      'matlist r(aspent_nofstop), format(%50.3g)',
      'display "E3_ANF1=" %16.12g el(r(aspent_nofstop),1,1)',
      'display "E3_ANF2=" %16.12g el(r(aspent_nofstop),2,1)',
      'display "E3_ANF3=" %16.12g el(r(aspent_nofstop),3,1)',
      'display "E3_ANF4=" %16.12g el(r(aspent_nofstop),4,1)'
    )
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Score z test")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = -3\\.0000")
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "power\\s*=\\s*0\\.9000")
  expect_manual_output_match(res, "H0\\s*=\\s*123\\.48")
  expect_manual_output_match(res, "Ha\\s*=\\s*197\\.78")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0658")
  expect_manual_output_match(res, "N fixed\\s*=\\s*186")
  expect_manual_output_match(res, "N max\\s*=\\s*198")
  # First three looks have no efficacy critical value, only futility bounds.
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.50", "0.2748", "0.3917", "99")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.75", "1.1214", "0.1311", "148")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.90", "1.6221", "0.0524", "178")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("1.00", "1.9600", "0.0250", "1.9600", "0.0250", "198")))
  expect_manual_output_match(res, "Look\\s+1(?:\\s*\\|\\s*|\\s+)0\\s*$")
  expect_manual_output_match(res, "Look\\s+2(?:\\s*\\|\\s*|\\s+)0\\s*$")
  expect_manual_output_match(res, "Look\\s+3(?:\\s*\\|\\s*|\\s+)0\\s*$")
  expect_manual_output_match(res, "Look\\s+4(?:\\s*\\|\\s*|\\s+)\\.025\\s*$")
  expect_equal(manual_num(res, "E3_ANF1"), 0)
  expect_equal(manual_num(res, "E3_ANF2"), 0)
  expect_equal(manual_num(res, "E3_ANF3"), 0)
  expect_equal(manual_num(res, "E3_ANF4"), 0.025, tolerance = 1e-8)
  expect_identical(manual_tag(res, "E3_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E3_FUTPARAM"), -3)
  expect_equal(manual_num(res, "E3_NLOOKS"), 4)
  expect_equal(manual_num(res, "E3_STOP"), 0)
  expect_equal(manual_num(res, "E3_BINDING"), 0)
  expect_equal(manual_num(res, "E3_ESS0"), 123.48, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_ESS1"), 197.78, tolerance = 0.01)
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0658, tolerance = 5e-4)
  expect_equal(manual_num(res, "E3_N_FIXED"), 186)
  expect_equal(manual_num(res, "E3_N_MAX"), 198)
  expect_equal(manual_num(res, "E3_Z_FIXED"), 1.959964, tolerance = 5e-4)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsdesign oneproportion oracle: example 1 score fixed sample size and Pocock bounds", {
  p0 <- 0.05
  pa <- 0.111
  n <- (qnorm(0.975) * sqrt(p0 * (1 - p0)) +
          qnorm(0.9) * sqrt(pa * (1 - pa)))^2 / (pa - p0)^2
  expect_equal(n, 185.0228, tolerance = 0.01)
  expect_equal(ceiling(n), 186)

  o <- manual_classical_efficacy(c(0.5, 1), 0.5, 0.025, 0.9, two_sided = FALSE)
  expect_equal(o$bounds, rep(2.1783, 2), tolerance = 5e-4)
  expect_equal(o$info_ratio, 1.1001, tolerance = 5e-4)
  expect_equal(ceiling(n * o$info_ratio), 204)
})

test_that("gsdesign oneproportion oracle: example 2 error-spending efficacy and futility solved independently", {
  t4 <- c(50, 75, 90, 100) / 100
  d <- manual_es_design(t4, eff_kind = "obfleming", fut_kind = "hsdecani",
                        alpha = 0.025, power = 0.9, two_sided = FALSE,
                        binding = FALSE, fut_gamma = -3)
  expect_equal(d$eff, c(2.9626, 2.3590, 2.1649, 2.0731), tolerance = 5e-4)
  expect_equal(d$fut, c(0.2963, 1.1477, 1.6551, 2.0731), tolerance = 5e-4)
  expect_equal(d$info_ratio, 1.0852, tolerance = 5e-4)
})

test_that("gsdesign oneproportion oracle: example 3 futility-only design solved independently", {
  p0 <- 0.05
  pa <- 0.111
  n <- (qnorm(0.975) * sqrt(p0 * (1 - p0)) +
          qnorm(0.9) * sqrt(pa * (1 - pa)))^2 / (pa - p0)^2
  t4 <- c(50, 75, 90, 100) / 100
  d <- manual_es_design(t4, eff_kind = NULL, fut_kind = "hsdecani",
                        alpha = 0.025, power = 0.9, two_sided = FALSE,
                        binding = FALSE, fut_gamma = -3)
  expect_equal(d$info_ratio, 1.0658, tolerance = 5e-4)
  expect_equal(d$fut, c(0.2748, 1.1214, 1.6221, 1.9600), tolerance = 5e-4)
  expect_equal(d$eff[4], qnorm(1 - 0.025), tolerance = 1e-6)
  expect_equal(ceiling(n * d$info_ratio), 198)
})
