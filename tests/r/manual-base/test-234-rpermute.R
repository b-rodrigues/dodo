# Stata 19 Base Reference Manual — permute
# https://www.stata.com/manuals/rpermute.pdf
#
# Example 1: Wilcoxon rank-sum test (permute2.dta)
#   use "permute2.dta", clear
#   list, sepby(group)
#   ranksum y, by(group)
#   set seed 1234
#   permute group r(sum_obs), reps(10000) dots(100): ranksum y, by(group)
#
# Example 2: Permutation tests with ANOVA (permute1.dta)
#   use "permute1.dta", clear
#   sort subject treatment
#   list subject treatment y in 1/20, abbrev(10)
#   anova y treatment subject
#   permute treatment F_treatment=e(F_1), reps(10000) strata(subject) saving(permanova) rseed(1234) nodots: anova y treatment subject
#
# Example 3: Wilcoxon rank-sum test using enumeration (permute2.dta)
#   use "permute2.dta", clear
#   tabulate group
#   egen r = rank(y)
#   permute group r(sum), enumerate nodrop nowarning dots(100): summarize r if group == 1, meanonly
#   -- Skipped (user pressed Break, r(1); 3.71e+12 permutations, ~12 years):
#      permute r r(sum), enumerate nodrop nowarning dots(100): summarize r if group == 1, meanonly
#
# Efficiency considerations for Monte Carlo permutations & enumeration (ttest):
#   permute x r(mu_1), reps(10000): ttest x, by(group)
#   permute group r(mu_1), reps(10000): ttest x, by(group)
#   permute group r(mu_1), enumerate: ttest x, by(group)
#   permute x r(mu_1), enumerate: ttest x, by(group)
#
# Options & replay (Quick start / Syntax / Stored results):
#   standardize (r(b_std)), level(#), title(text) (r(title)), permute using filename
#
# Non-executable prose templates / fragments intentionally omitted:
#   permute permvar exp list, reps(#): command
#   permute permvar exp list, enumerate: command
#   permute group ...
#   permute y ...

test_that("permute: Example 1 Wilcoxon rank-sum Monte Carlo permutation and r()", {
  res <- run_manual_example(
    c(
      'use "permute2.dta", clear',
      "list, sepby(group)",
      "ranksum y, by(group)",
      "set seed 1234",
      "permute group r(sum_obs), reps(10000) dots(100): ranksum y, by(group)",
      'display "R_N=" r(N)',
      'display "R_NREPS=" r(n_reps)',
      'display "R_KEXP=" r(k_exp)',
      'display "R_KEEXP=" r(k_eexp)',
      'display "R_LEVEL=" r(level)',
      'display "R_CMD=" r(cmd)',
      'display "R_COMMAND=" r(command)',
      'display "R_PERMVAR=" r(permvar)',
      'display "R_EXP1=" r(exp1)',
      'display "R_TITLE=" r(title)',
      'display "R_B=" el(r(b),1,1)',
      'display "R_NN=" el(r(n),1,1)',
      'display "R_CL=" el(r(c_lower),1,1)',
      'display "R_CU=" el(r(c_upper),1,1)',
      'display "R_PL=" %12.8f el(r(p_lower),1,1)',
      'display "R_PU=" %12.8f el(r(p_upper),1,1)',
      'display "R_P2=" %12.8f el(r(p_twosided),1,1)',
      'display "R_SEL=" %12.8f el(r(se_p_lower),1,1)',
      'display "R_SEU=" %12.8f el(r(se_p_upper),1,1)',
      'display "R_SE2=" %12.8f el(r(se_p_twosided),1,1)',
      'display "R_CIL_L=" %12.8f el(r(ci_p_lower),1,1)',
      'display "R_CIL_U=" %12.8f el(r(ci_p_lower),2,1)',
      'display "R_CIU_L=" %12.8f el(r(ci_p_upper),1,1)',
      'display "R_CIU_U=" %12.8f el(r(ci_p_upper),2,1)',
      'display "R_CI2_L=" %12.8f el(r(ci_p_twosided),1,1)',
      'display "R_CI2_U=" %12.8f el(r(ci_p_twosided),2,1)',
      'display "R_RNG=" strlen(r(rngstate))'
    ),
    data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list, sepby(group) — all 17 observations from Stata 19 manual p. 6
  expect_manual_output_match(res, "1\\.\\s+1\\s+6")
  expect_manual_output_match(res, "3\\.\\s+1\\s+20")
  expect_manual_output_match(res, "6\\.\\s+1\\s+5")
  expect_manual_output_match(res, "7\\.\\s+0\\s+2")
  expect_manual_output_match(res, "10\\.\\s+0\\s+0")
  expect_manual_output_match(res, "14\\.\\s+0\\s+12")
  expect_manual_output_match(res, "17\\.\\s+0\\s+5")

  # ranksum exact deterministic output (Stata 19 manual p. 7)
  expect_manual_output_match(res, "Two-sample Wilcoxon rank-sum \\(Mann-\\s*Whitney\\) test")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(11, 79, 99), tol = 0, label = "ranksum g0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(6, 74, 54), tol = 0, label = "ranksum g1")
  expect_manual_output_match(res, "Combined\\s+17\\s+153\\s+153")
  expect_manual_output_match(res, "Unadjusted variance\\s+99\\.00")
  expect_manual_output_match(res, "Adjustment for ties\\s+-0\\.97")
  expect_manual_output_match(res, "Adjusted variance\\s+98\\.03")
  expect_manual_output_match(res, "z\\s+=\\s+-2\\.020")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0434")
  # Exact prob verified in R via full enumeration: 2 * 270 / 12376 = 0.043633 -> 0.0436
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0436), tol = 1e-4, label = "ranksum exact prob")

  # permute header, warning, and notes
  expect_manual_output_match(res, "warning:\\s+ranksum does not set e\\(sample\\)")
  expect_manual_output_match(res, "Permutations \\(10,000\\):.*10,000 done")
  expect_manual_output_match(res, "Monte Carlo permutation results\\s+Number of observations\\s+=\\s+17")
  expect_manual_output_match(res, "Permutation variable:\\s+group\\s+Number of permutations\\s+=\\s+10,000")
  expect_manual_output_match(res, "Command:\\s+ranksum y, by\\(group\\)")
  expect_manual_output_match(res, "_pm_1:\\s+r\\(sum_obs\\)")
  expect_manual_output_match(res, "Notes:\\s+For lower one-sided test")

  # Approx: Monte Carlo permutation counts differ slightly due to PRNG stream (~7*SE slack).
  expect_manual_row_approx(
    res, "^\\s*_pm_1\\s+79\\s+lower\\s+",
    c(223, 10000, 0.0223, 0.0015, 0.0195, 0.0254),
    tol = c(100, 0, 0.01, 0.002, 0.01, 0.01), label = "perm lower"
  )
  expect_manual_row_approx(
    res, "^\\s*upper\\s+",
    c(9817, 10000, 0.9817, 0.0013, 0.9789, 0.9842),
    tol = c(100, 0, 0.01, 0.002, 0.01, 0.01), label = "perm upper"
  )
  expect_manual_row_approx(
    res, "^\\s*two-sided\\s+",
    c(0.0446, 0.0021, 0.0406, 0.0486),
    tol = c(0.015, 0.003, 0.015, 0.015), label = "perm two-sided"
  )

  # Stored r() results per Stata 19 manual pp. 14-15
  expect_equal(manual_num(res, "R_N"), 17)
  expect_equal(manual_num(res, "R_NREPS"), 10000)
  expect_equal(manual_num(res, "R_KEXP"), 1)
  expect_equal(manual_num(res, "R_KEEXP"), 0)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_identical(manual_tag(res, "R_CMD"), "permute")
  expect_identical(manual_tag(res, "R_COMMAND"), "ranksum y, by(group)")
  expect_identical(manual_tag(res, "R_PERMVAR"), "group")
  expect_identical(manual_tag(res, "R_EXP1"), "r(sum_obs)")
  expect_identical(manual_tag(res, "R_TITLE"), "Monte Carlo permutation results")
  expect_equal(manual_num(res, "R_B"), 79, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_NN"), 10000)
  expect_gt(manual_num(res, "R_RNG"), 0)

  # Exact internal mathematical consistency of p, SE(p), and CI(p) formulas
  # (Stata 19 manual Methods and formulas p. 15)
  nn <- manual_num(res, "R_NN")
  cl <- manual_num(res, "R_CL")
  cu <- manual_num(res, "R_CU")
  pl <- cl / nn
  pu <- cu / nn
  c2 <- min(nn, 2 * min(cl, cu))
  p2 <- c2 / nn
  expect_equal(manual_num(res, "R_PL"), pl, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_PU"), pu, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_P2"), p2, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_SEL"), sqrt(pl * (1 - pl) / nn), tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SEU"), sqrt(pu * (1 - pu) / nn), tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SE2"), sqrt(p2 * (1 - p2) / nn), tolerance = 1e-6)
  cil <- binom.test(cl, nn, conf.level = 0.95)$conf.int
  ciu <- binom.test(cu, nn, conf.level = 0.95)$conf.int
  se2 <- sqrt(p2 * (1 - p2) / nn)
  ci2_l <- max(0, p2 - qnorm(0.975) * se2)
  ci2_u <- min(1, p2 + qnorm(0.975) * se2)
  expect_equal(manual_num(res, "R_CIL_L"), cil[[1]], tolerance = 1e-6)
  expect_equal(manual_num(res, "R_CIL_U"), cil[[2]], tolerance = 1e-6)
  expect_equal(manual_num(res, "R_CIU_L"), ciu[[1]], tolerance = 1e-6)
  expect_equal(manual_num(res, "R_CIU_U"), ciu[[2]], tolerance = 1e-6)
  expect_equal(manual_num(res, "R_CI2_L"), ci2_l, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_CI2_U"), ci2_u, tolerance = 1e-6)
})

test_that("permute: Example 2 stratified ANOVA permutation test and saving()", {
  res <- run_manual_example(
    c(
      'use "permute1.dta", clear',
      "sort subject treatment",
      "list subject treatment y in 1/20, abbrev(10)",
      "anova y treatment subject",
      "permute treatment F_treatment=e(F_1), reps(10000) strata(subject) saving(permanova) rseed(1234) nodots: anova y treatment subject",
      'display "R_N=" r(N)',
      'display "R_NSTRATA=" r(n_strata)',
      'display "R_NREPS=" r(n_reps)',
      'display "R_KEXP=" r(k_exp)',
      'display "R_KEEXP=" r(k_eexp)',
      'display "R_LEVEL=" r(level)',
      'display "R_CMD=" r(cmd)',
      'display "R_COMMAND=" r(command)',
      'display "R_PERMVAR=" r(permvar)',
      'display "R_STRATA=" r(strata)',
      'display "R_EXP1=" r(exp1)',
      'display "R_B=" %12.6f el(r(b),1,1)',
      'display "R_NN=" el(r(n),1,1)',
      'display "R_CL=" el(r(c_lower),1,1)',
      'display "R_CU=" el(r(c_upper),1,1)',
      'display "R_PL=" %12.8f el(r(p_lower),1,1)',
      'display "R_PU=" %12.8f el(r(p_upper),1,1)',
      'display "R_P2=" %12.8f el(r(p_twosided),1,1)',
      'display "R_RNG=" strlen(r(rngstate))'
    ),
    data = c("permute1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list check (Stata 19 manual p. 9)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+1\\s+1\\s+", c(4.407557), tol = 1e-6, label = "list obs 1")
  expect_manual_row_approx(res, "^\\s*5\\.\\s+1\\s+5\\s+", c(3.899775), tol = 1e-6, label = "list obs 5")
  expect_manual_row_approx(res, "^\\s*10\\.\\s+1\\s+10\\s+", c(4.896333), tol = 1e-6, label = "list obs 10")
  expect_manual_row_approx(res, "^\\s*11\\.\\s+2\\s+1\\s+", c(5.693386), tol = 1e-6, label = "list obs 11")
  expect_manual_row_approx(res, "^\\s*15\\.\\s+2\\s+5\\s+", c(5.092277), tol = 1e-6, label = "list obs 15")
  expect_manual_row_approx(res, "^\\s*20\\.\\s+2\\s+10\\s+", c(6.951727), tol = 1e-6, label = "list obs 20")

  # anova exact table (Stata 19 manual p. 10)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+50\\s+R-squared\\s+=\\s+0\\.3544")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.914159\\d?\\s+Adj R-squared\\s+=\\s+0\\.1213")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(16.518219, 13, 1.2706322, 1.52, 0.1574), tol = c(1e-5, 0, 1e-6, 1e-2, 1e-4), label = "anova Model")
  expect_manual_row_approx(res, "^\\s*treatment\\s+", c(13.022671, 9, 1.4469634, 1.73, 0.1174), tol = c(1e-5, 0, 1e-6, 1e-2, 1e-4), label = "anova treatment")
  expect_manual_row_approx(res, "^\\s*subject\\s+", c(3.4955481, 4, 0.87388703, 1.05, 0.3973), tol = c(1e-6, 0, 1e-7, 1e-2, 1e-4), label = "anova subject")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(30.08475, 36, 0.83568751), tol = c(1e-5, 0, 1e-7), label = "anova Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(46.602969, 49, 0.951081), tol = c(1e-5, 0, 1e-6), label = "anova Total")

  # permute header & results (Stata 19 manual p. 11)
  expect_manual_output_match(res, "Monte Carlo permutation results\\s+Number of observations\\s+=\\s+50")
  expect_manual_output_match(res, "Permutation variable:\\s+treatment\\s+Number of strata\\s+=\\s+5")
  expect_manual_output_match(res, "Number of permutations\\s+=\\s+10,000")
  expect_manual_output_match(res, "Command:\\s+anova y treatment subject")
  expect_manual_output_match(res, "F_treatment:\\s+e\\(F_1\\)")
  # T(obs) = 1.731465 is deterministic; MC counts/p-values get modest slack (~7*SE at reps=10,000)
  expect_manual_row_approx(
    res, "^\\s*F_treatment\\s+",
    c(1.731465),
    tol = 1e-5, label = "anova perm T(obs)"
  )
  expect_manual_row_approx(
    res, "^\\s*F_treatment\\s+1\\.731465\\s+lower\\s+",
    c(8788, 10000, 0.8788, 0.0033, 0.8722, 0.8851),
    tol = c(250, 0, 0.025, 0.003, 0.025, 0.025), label = "anova perm lower"
  )
  expect_manual_row_approx(
    res, "^\\s*upper\\s+",
    c(1212, 10000, 0.1212, 0.0033, 0.1149, 0.1278),
    tol = c(250, 0, 0.025, 0.003, 0.025, 0.025), label = "anova perm upper"
  )
  expect_manual_row_approx(
    res, "^\\s*two-sided\\s+",
    c(0.2424, 0.0043, 0.2340, 0.2508),
    tol = c(0.03, 0.004, 0.03, 0.03), label = "anova perm two-sided"
  )

  expect_equal(manual_num(res, "R_N"), 50)
  expect_equal(manual_num(res, "R_NSTRATA"), 5)
  expect_equal(manual_num(res, "R_NREPS"), 10000)
  expect_equal(manual_num(res, "R_KEXP"), 1)
  expect_equal(manual_num(res, "R_KEEXP"), 0)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_identical(manual_tag(res, "R_CMD"), "permute")
  expect_identical(manual_tag(res, "R_COMMAND"), "anova y treatment subject")
  expect_identical(manual_tag(res, "R_PERMVAR"), "treatment")
  expect_identical(manual_tag(res, "R_STRATA"), "subject")
  expect_identical(manual_tag(res, "R_EXP1"), "e(F_1)")
  expect_equal(manual_num(res, "R_B"), 1.731465, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_NN"), 10000)
  expect_gt(manual_num(res, "R_RNG"), 0)

  # Exact internal consistency of p-values and saved permanova.dta
  nn <- manual_num(res, "R_NN")
  cl <- manual_num(res, "R_CL")
  cu <- manual_num(res, "R_CU")
  expect_equal(manual_num(res, "R_PL"), cl / nn, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_PU"), cu / nn, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_P2"), min(1, 2 * min(cl / nn, cu / nn)), tolerance = 1e-7)

  saved <- file.path(res$workdir, "permanova.dta")
  expect_true(file.exists(saved), info = "Expected saving(permanova) to create permanova.dta")
  if (file.exists(saved)) {
    df <- haven::read_dta(saved)
    expect_equal(nrow(df), 10000L)
    expect_true("F_treatment" %in% names(df))
    t_obs <- manual_num(res, "R_B")
    expect_equal(sum(df$F_treatment <= t_obs + 1e-7, na.rm = TRUE), cl)
    expect_equal(sum(df$F_treatment >= t_obs - 1e-7, na.rm = TRUE), cu)
  }
})

test_that("permute: Example 3 exact enumeration of Wilcoxon rank-sum statistic", {
  # Note: the second enumeration command permuting r (3.71e+12 permutations, user Break r(1))
  # is intentionally skipped.
  res <- run_manual_example(
    c(
      'use "permute2.dta", clear',
      "tabulate group",
      "egen r = rank(y)",
      "permute group r(sum), enumerate nodrop nowarning dots(100): summarize r if group == 1, meanonly",
      'display "R_N=" r(N)',
      'display "R_NREPS=" r(n_reps)',
      'display "R_KEXP=" r(k_exp)',
      'display "R_KEEXP=" r(k_eexp)',
      'display "R_LEVEL=" r(level)',
      'display "R_CMD=" r(cmd)',
      'display "R_COMMAND=" r(command)',
      'display "R_PERMVAR=" r(permvar)',
      'display "R_EXP1=" r(exp1)',
      'display "R_ENUM=" r(enumerate)',
      'display "R_B=" el(r(b),1,1)',
      'display "R_NN=" el(r(n),1,1)',
      'display "R_CL=" el(r(c_lower),1,1)',
      'display "R_CU=" el(r(c_upper),1,1)',
      'display "R_PL=" %12.8f el(r(p_lower),1,1)',
      'display "R_PU=" %12.8f el(r(p_upper),1,1)',
      'display "R_P2=" %12.8f el(r(p_twosided),1,1)'
    ),
    data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate group (Stata 19 manual p. 12)
  expect_manual_row_approx(res, "^\\s*0\\s+", c(11, 64.71, 64.71), tol = c(0, 1e-2, 1e-2), label = "tab g0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(6, 35.29, 100.00), tol = c(0, 1e-2, 1e-2), label = "tab g1")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(17, 100.00), tol = c(0, 1e-2), label = "tab Total")

  # Exact enumeration header (no MC error)
  expect_manual_output_match(res, "\\(enumerating all 12,376 possible permutations\\)")
  expect_manual_output_match(res, "Enumeration permutation results")
  expect_manual_output_match(res, "Number of observations\\s+=\\s+17")
  expect_manual_output_match(res, "Number of permutations\\s+=\\s+12,376")
  expect_manual_output_match(res, "Permutation variable:\\s+group")
  expect_manual_output_match(res, "Command:\\s+summarize r if group == 1, meanonly")
  expect_manual_output_match(res, "_pm_1:\\s+r\\(sum\\)")

  # Exact counts & p-values — zero MC slack!
  expect_manual_row_approx(res, "^\\s*_pm_1\\s+74\\s+lower\\s+", c(12142, 12376, 0.9811), tol = c(0, 0, 1e-4), label = "enum lower")
  expect_manual_row_approx(res, "^\\s*upper\\s+", c(270, 12376, 0.0218), tol = c(0, 0, 1e-4), label = "enum upper")
  expect_manual_row_approx(res, "^\\s*two-sided\\s+", c(0.0436), tol = 1e-4, label = "enum two-sided")

  # Stored r() results per Stata 19 manual pp. 14-15
  expect_equal(manual_num(res, "R_N"), 17)
  expect_equal(manual_num(res, "R_NREPS"), 12376)
  expect_equal(manual_num(res, "R_KEXP"), 1)
  expect_equal(manual_num(res, "R_KEEXP"), 0)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_identical(manual_tag(res, "R_CMD"), "permute")
  expect_identical(manual_tag(res, "R_COMMAND"), "summarize r if group == 1, meanonly")
  expect_identical(manual_tag(res, "R_PERMVAR"), "group")
  expect_identical(manual_tag(res, "R_EXP1"), "r(sum)")
  expect_identical(manual_tag(res, "R_ENUM"), "enumerate")
  expect_equal(manual_num(res, "R_B"), 74, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_NN"), 12376)
  expect_equal(manual_num(res, "R_CL"), 12142)
  expect_equal(manual_num(res, "R_CU"), 270)
  expect_equal(manual_num(res, "R_PL"), 12142 / 12376, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_PU"), 270 / 12376, tolerance = 1e-7)
  expect_equal(manual_num(res, "R_P2"), 2 * 270 / 12376, tolerance = 1e-7)
})

test_that("permute: Efficiency considerations with ttest (MC and enumeration)", {
  # Exact commands from Stata 19 manual pp. 13-14 on a small 6-observation dataset
  # (x = 1,2,3 for group=0; x = 5,7,10 for group=1).
  # Exact enumeration: C(6,3)=20 permutations of group, 6!=720 permutations of x.
  res <- run_manual_example(
    c(
      "clear",
      "set obs 6",
      "gen group = _n > 3",
      "gen x = 1 in 1",
      "replace x = 2 in 2",
      "replace x = 3 in 3",
      "replace x = 5 in 4",
      "replace x = 7 in 5",
      "replace x = 10 in 6",
      "permute group r(mu_1), enumerate: ttest x, by(group)",
      'display "EG_NREPS=" r(n_reps)',
      'display "EG_B=" el(r(b),1,1)',
      'display "EG_CL=" el(r(c_lower),1,1)',
      'display "EG_CU=" el(r(c_upper),1,1)',
      'display "EG_PL=" %12.8f el(r(p_lower),1,1)',
      'display "EG_PU=" %12.8f el(r(p_upper),1,1)',
      'display "EG_P2=" %12.8f el(r(p_twosided),1,1)',
      'display "EG_PERMVAR=" r(permvar)',
      "permute x r(mu_1), enumerate: ttest x, by(group)",
      'display "EX_NREPS=" r(n_reps)',
      'display "EX_B=" el(r(b),1,1)',
      'display "EX_CL=" el(r(c_lower),1,1)',
      'display "EX_CU=" el(r(c_upper),1,1)',
      'display "EX_PL=" %12.8f el(r(p_lower),1,1)',
      'display "EX_PU=" %12.8f el(r(p_upper),1,1)',
      'display "EX_P2=" %12.8f el(r(p_twosided),1,1)',
      'display "EX_PERMVAR=" r(permvar)',
      "set seed 1234",
      "permute x r(mu_1), reps(10000): ttest x, by(group)",
      'display "MCX_NREPS=" r(n_reps)',
      'display "MCX_B=" el(r(b),1,1)',
      'display "MCX_CL=" el(r(c_lower),1,1)',
      'display "MCX_PL=" %12.8f el(r(p_lower),1,1)',
      'display "MCX_PERMVAR=" r(permvar)',
      "set seed 1234",
      "permute group r(mu_1), reps(10000): ttest x, by(group)",
      'display "MCG_NREPS=" r(n_reps)',
      'display "MCG_B=" el(r(b),1,1)',
      'display "MCG_CL=" el(r(c_lower),1,1)',
      'display "MCG_PL=" %12.8f el(r(p_lower),1,1)',
      'display "MCG_PERMVAR=" r(permvar)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Exact enumeration of group: C(6,3) = 20 distinct permutations
  expect_equal(manual_num(res, "EG_NREPS"), 20)
  expect_equal(manual_num(res, "EG_B"), 2, tolerance = 1e-8)
  expect_equal(manual_num(res, "EG_CL"), 1)
  expect_equal(manual_num(res, "EG_CU"), 20)
  expect_equal(manual_num(res, "EG_PL"), 1 / 20, tolerance = 1e-7)
  expect_equal(manual_num(res, "EG_PU"), 1, tolerance = 1e-7)
  expect_equal(manual_num(res, "EG_P2"), 2 / 20, tolerance = 1e-7)
  expect_identical(manual_tag(res, "EG_PERMVAR"), "group")

  # Exact enumeration of x: 6! = 720 distinct permutations; 3!*3! = 36 yield mu_1 == 2
  expect_equal(manual_num(res, "EX_NREPS"), 720)
  expect_equal(manual_num(res, "EX_B"), 2, tolerance = 1e-8)
  expect_equal(manual_num(res, "EX_CL"), 36)
  expect_equal(manual_num(res, "EX_CU"), 720)
  expect_equal(manual_num(res, "EX_PL"), 36 / 720, tolerance = 1e-7)
  expect_equal(manual_num(res, "EX_PU"), 1, tolerance = 1e-7)
  expect_equal(manual_num(res, "EX_P2"), 2 * 36 / 720, tolerance = 1e-7)
  expect_identical(manual_tag(res, "EX_PERMVAR"), "x")

  # MC permutations (exact population p_lower = 0.05; SE = sqrt(0.05*0.95/10000) = 0.00218)
  expect_equal(manual_num(res, "MCX_NREPS"), 10000)
  expect_equal(manual_num(res, "MCX_B"), 2, tolerance = 1e-8)
  expect_equal(manual_num(res, "MCX_PL"), manual_num(res, "MCX_CL") / 10000, tolerance = 1e-7)
  expect_equal(manual_num(res, "MCX_PL"), 0.05, tolerance = 0.015)
  expect_identical(manual_tag(res, "MCX_PERMVAR"), "x")

  expect_equal(manual_num(res, "MCG_NREPS"), 10000)
  expect_equal(manual_num(res, "MCG_B"), 2, tolerance = 1e-8)
  expect_equal(manual_num(res, "MCG_PL"), manual_num(res, "MCG_CL") / 10000, tolerance = 1e-7)
  expect_equal(manual_num(res, "MCG_PL"), 0.05, tolerance = 0.015)
  expect_identical(manual_tag(res, "MCG_PERMVAR"), "group")
})

test_that("permute: standardize, title(), level(), and replay using saved file", {
  res <- run_manual_example(
    c(
      'use "permute2.dta", clear',
      'permute group r(sum_obs), reps(200) rseed(42) standardize title("My title") level(90) saving(pout, replace) nodots: ranksum y, by(group)',
      'display "STD_B=" %12.8f el(r(b),1,1)',
      'display "STD_Z=" %12.8f el(r(b_std),1,1)',
      'display "OPT_LVL=" r(level)',
      'display "OPT_TTL=" r(title)',
      "permute using pout"
    ),
    data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "My title\\s+Number of observations\\s+=\\s+17")
  expect_manual_output_match(res, "\\[90% CI\\(p\\)\\]")
  expect_equal(manual_num(res, "OPT_LVL"), 90)
  expect_identical(manual_tag(res, "OPT_TTL"), "My title")

  # Verify r(b_std) matches [T_obs - mean(T)] / sqrt(Var(T)) with 1/n variance (manual p. 15)
  saved <- file.path(res$workdir, "pout.dta")
  expect_true(file.exists(saved))
  if (file.exists(saved)) {
    df <- haven::read_dta(saved)
    vals <- df[[1]]
    vals <- vals[is.finite(vals)]
    mu <- mean(vals)
    v_n <- mean((vals - mu)^2)
    z_exp <- (manual_num(res, "STD_B") - mu) / sqrt(v_n)
    expect_equal(manual_num(res, "STD_Z"), z_exp, tolerance = 1e-4)
  }
})
