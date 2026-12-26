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
#   -- Skipped (user pressed Break, r(1); 3.71e+12 permutations):
#      permute r r(sum), enumerate nodrop nowarning dots(100): summarize r if group == 1, meanonly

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
      'display "R_B=" el(r(b),1,1)',
      'display "R_NN=" el(r(n),1,1)',
      'display "R_CL=" el(r(c_lower),1,1)',
      'display "R_CU=" el(r(c_upper),1,1)',
      'display "R_PL=" %10.4f el(r(p_lower),1,1)',
      'display "R_PU=" %10.4f el(r(p_upper),1,1)',
      'display "R_P2=" %10.4f el(r(p_twosided),1,1)',
      'display "R_RNG=" strlen(r(rngstate))'
    ),
    data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list check
  expect_manual_output_match(res, "1\\.\\s+1\\s+6")
  expect_manual_output_match(res, "17\\.\\s+0\\s+5")

  # ranksum exact deterministic output
  expect_manual_output_match(res, "Two-sample Wilcoxon rank-sum \\(Mann-\\s*Whitney\\) test")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(11, 79, 99), tol = 0, label = "ranksum g0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(6, 74, 54), tol = 0, label = "ranksum g1")
  expect_manual_output_match(res, "Combined\\s+17\\s+153\\s+153")
  expect_manual_output_match(res, "Unadjusted variance\\s+99\\.00")
  expect_manual_output_match(res, "Adjustment for ties\\s+-0\\.97")
  expect_manual_output_match(res, "Adjusted variance\\s+98\\.03")
  expect_manual_output_match(res, "z\\s+=\\s+-2\\.020")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0434")
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0436), tol = 1e-4, label = "ranksum exact prob")

  # permute header & warning
  expect_manual_output_match(res, "warning:\\s+ranksum does not set e\\(sample\\)")
  expect_manual_output_match(res, "Monte Carlo permutation results\\s+Number of observations\\s+=\\s+17")
  expect_manual_output_match(res, "Permutation variable:\\s+group\\s+Number of permutations\\s+=\\s+10,000")
  expect_manual_output_match(res, "Command:\\s+ranksum y, by\\(group\\)")
  expect_manual_output_match(res, "_pm_1:\\s+r\\(sum_obs\\)")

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

  # Stored r() results per Stata 19 manual
  expect_equal(manual_num(res, "R_N"), 17)
  expect_equal(manual_num(res, "R_NREPS"), 10000)
  expect_equal(manual_num(res, "R_KEXP"), 1)
  expect_equal(manual_num(res, "R_KEEXP"), 0)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_identical(manual_tag(res, "R_CMD"), "permute")
  expect_identical(manual_tag(res, "R_COMMAND"), "ranksum y, by(group)")
  expect_identical(manual_tag(res, "R_PERMVAR"), "group")
  expect_identical(manual_tag(res, "R_EXP1"), "r(sum_obs)")
  expect_equal(manual_num(res, "R_B"), 79, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_NN"), 10000)
  expect_equal(manual_num(res, "R_PL"), 0.0223, tolerance = 0.01)
  expect_equal(manual_num(res, "R_PU"), 0.9817, tolerance = 0.01)
  expect_equal(manual_num(res, "R_P2"), 0.0446, tolerance = 0.015)
  expect_gt(manual_num(res, "R_RNG"), 0)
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
      'display "R_STRATA=" r(strata)',
      'display "R_B=" %12.6f el(r(b),1,1)',
      'display "R_PU=" %10.4f el(r(p_upper),1,1)'
    ),
    data = c("permute1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list check
  expect_manual_row_approx(res, "^\\s*1\\.\\s+1\\s+1\\s+", c(4.407557), tol = 1e-5, label = "list obs 1")
  expect_manual_row_approx(res, "^\\s*20\\.\\s+2\\s+10\\s+", c(6.951727), tol = 1e-5, label = "list obs 20")

  # anova exact table
  expect_manual_output_match(res, "Number of obs\\s+=\\s+50\\s+R-squared\\s+=\\s+0\\.3544")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.914159\\d?\\s+Adj R-squared\\s+=\\s+0\\.1213")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(16.518219, 13, 1.2706322, 1.52, 0.1574), tol = c(1e-5, 0, 1e-6, 1e-2, 1e-4), label = "anova Model")
  expect_manual_row_approx(res, "^\\s*treatment\\s+", c(13.022671, 9, 1.4469634, 1.73, 0.1174), tol = c(1e-5, 0, 1e-6, 1e-2, 1e-4), label = "anova treatment")
  expect_manual_row_approx(res, "^\\s*subject\\s+", c(3.4955481, 4, 0.87388703, 1.05, 0.3973), tol = c(1e-6, 0, 1e-7, 1e-2, 1e-4), label = "anova subject")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(30.08475, 36, 0.83568751), tol = c(1e-5, 0, 1e-7), label = "anova Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(46.602969, 49, 0.951081), tol = c(1e-5, 0, 1e-6), label = "anova Total")

  # permute header & results (requires anova to store e(F_1))
  expect_manual_output_match(res, "Number of strata\\s+=\\s+5")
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
  expect_identical(manual_tag(res, "R_STRATA"), "subject")
  expect_equal(manual_num(res, "R_B"), 1.731465, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_PU"), 0.1212, tolerance = 0.025)

  # saving(permanova) created permanova.dta with 10,000 rows and F_treatment
  saved <- file.path(res$workdir, "permanova.dta")
  expect_true(file.exists(saved), info = "Expected saving(permanova) to create permanova.dta")
  if (file.exists(saved)) {
    df <- haven::read_dta(saved)
    expect_equal(nrow(df), 10000L)
    expect_true("F_treatment" %in% names(df))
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
      'display "R_ENUM=" r(enumerate)',
      'display "R_B=" el(r(b),1,1)',
      'display "R_NN=" el(r(n),1,1)',
      'display "R_CL=" el(r(c_lower),1,1)',
      'display "R_CU=" el(r(c_upper),1,1)',
      'display "R_PL=" %10.4f el(r(p_lower),1,1)',
      'display "R_PU=" %10.4f el(r(p_upper),1,1)',
      'display "R_P2=" %10.4f el(r(p_twosided),1,1)'
    ),
    data = c("permute2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate group
  expect_manual_row_approx(res, "^\\s*0\\s+", c(11, 64.71, 64.71), tol = c(0, 1e-2, 1e-2), label = "tab g0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(6, 35.29, 100.00), tol = c(0, 1e-2, 1e-2), label = "tab g1")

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

  # Stored r() results per Stata 19 manual
  expect_equal(manual_num(res, "R_N"), 17)
  expect_equal(manual_num(res, "R_NREPS"), 12376)
  expect_identical(manual_tag(res, "R_ENUM"), "enumerate")
  expect_equal(manual_num(res, "R_B"), 74, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_NN"), 12376)
  expect_equal(manual_num(res, "R_CL"), 12142)
  expect_equal(manual_num(res, "R_CU"), 270)
  expect_equal(manual_num(res, "R_PL"), 12142 / 12376, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_PU"), 270 / 12376, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_P2"), 2 * 270 / 12376, tolerance = 1e-4)
})
