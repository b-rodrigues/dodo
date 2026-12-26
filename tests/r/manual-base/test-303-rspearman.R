# Stata 19 Base Reference Manual — spearman
# https://www.stata.com/manuals/rspearman.pdf
#
# Example 1 (states2.dta):
#   use "states2.dta"
#   pwcorr mrgrate divorce_rate medage, sig
#   spearman mrgrate divorce_rate medage, stats(rho p)
#   ktau mrgrate divorce_rate medage, stats(taua taub p)
#
# Example 2 (auto.dta):
#   use "auto.dta"
#   spearman mpg rep78
#   spearman mpg rep78, stats(rho) matrix
#   spearman mpg price rep78, pw stats(rho obs p) star(0.01)
#   ktau mpg price rep78, stats(taua taub score se p) bonferroni
#
# Example 3 (auto.dta):
#   set seed 1234
#   spearman mpg gear_ratio if foreign == 1, exact
#   spearman mpg gear_ratio if foreign == 1,
#       exact(montecarlo, reps(1000000) dots(10000) rseed(1234) show)
#
# Example 4 (auto.dta):
#   spearman mpg gear_ratio if foreign == 1 & mpg <= 24,
#       exact(enumerate, dots(10000))
#   tabulate mpg if foreign == 1 & mpg <= 24

test_that("spearman: manual example 1 pwcorr, spearman, and ktau on states2", {
  res <- run_manual_example(
    c(
      'use "states2.dta", clear',
      "pwcorr mrgrate divorce_rate medage, sig",
      'display "=== SPEARMAN ==="',
      "spearman mrgrate divorce_rate medage, stats(rho p)",
      'display "S_N=" r(N)',
      'display "S_RHO=" r(rho)',
      'display "S_P=" r(p)',
      'display "S_RHO_12=" r(Rho)[2,1]',
      'display "S_RHO_13=" r(Rho)[3,1]',
      'display "S_P_13=" r(P)[3,1]',
      'display "S_P_23=" r(P)[3,2]',
      'display "S_NOBS_11=" r(Nobs)[1,1]',
      'display "=== KTAU ==="',
      "ktau mrgrate divorce_rate medage, stats(taua taub p)",
      'display "K_N=" r(N)',
      'display "K_TAUA=" r(tau_a)',
      'display "K_TAUB=" r(tau_b)',
      'display "K_SCORE=" r(score)',
      'display "K_SE=" r(se_score)',
      'display "K_P=" r(p)',
      'display "K_TAUA_21=" r(Tau_a)[2,1]',
      'display "K_TAUB_21=" r(Tau_b)[2,1]',
      'display "K_SCORE_32=" r(Score)[3,2]',
      'display "K_SESCORE_32=" r(Se_Score)[3,2]',
      'display "K_P_31=" r(P)[3,1]',
      'display "K_NOBS_11=" r(Nobs)[1,1]'
    ),
    data = c("states2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # pwcorr mrgrate divorce_rate medage, sig
  expect_manual_output_match(res, "mrgrate\\s+1\\.0000")
  expect_manual_output_match(res, "divorce_rate\\s+0\\.7895\\s+1\\.0000")
  expect_manual_output_match(res, "^\\s+0\\.0000\\s*$")
  expect_manual_output_match(res, "medage\\s+0\\.0011\\s+-0\\.1526\\s+1\\.0000")
  expect_manual_output_match(res, "^\\s+0\\.9941\\s+0\\.2900\\s*$")

  # spearman mrgrate divorce_rate medage, stats(rho p)
  expect_manual_output_match(res, "divorce_rate\\s+0\\.6933\\s+1\\.0000")
  expect_manual_output_match(res, "medage\\s+-0\\.4869\\s+-0\\.2455\\s+1\\.0000")
  # Stata's 4-parameter beta approximation gives 0.0004 for (medage, mrgrate).
  expect_manual_output_match(res, "^\\s+0\\.0004\\s+0\\.0857\\b")
  expect_equal(manual_num(res, "S_N"), 50)
  expect_equal(manual_num(res, "S_RHO"), -0.2455, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_P"), 0.0857, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_RHO_12"), 0.6933, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_RHO_13"), -0.4869, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_P_13"), 0.0004, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_P_23"), 0.0857, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_NOBS_11"), 50)

  # ktau mrgrate divorce_rate medage, stats(taua taub p)
  expect_manual_output_match(res, "mrgrate\\s+0\\.9829")
  expect_manual_output_match(res, "divorce_rate\\s+0\\.5110\\s+0\\.9804")
  expect_manual_output_match(res, "^\\s+0\\.5206\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "medage\\s+-0\\.3486\\s+-0\\.1698\\s+0\\.9845")
  expect_manual_output_match(res, "^\\s+-0\\.3544\\s+-0\\.1728\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "^\\s+0\\.0004\\s+0\\.0828\\b")
  expect_equal(manual_num(res, "K_N"), 50)
  expect_equal(manual_num(res, "K_TAUA"), -0.1698, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_TAUB"), -0.1728, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_SCORE"), -208)
  expect_equal(manual_num(res, "K_SE"), 119.3302445, tolerance = 1e-5)
  expect_equal(manual_num(res, "K_P"), 0.0828, tolerance = 5e-5)
  # Exact stored matrix names from Stata 19 Stored results: r(Tau_a), r(Tau_b), r(Score), r(Se_Score), r(Nobs).
  expect_equal(manual_num(res, "K_TAUA_21"), 0.5110, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_TAUB_21"), 0.5206, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_SCORE_32"), -208)
  expect_equal(manual_num(res, "K_SESCORE_32"), 119.3302445, tolerance = 1e-5)
  expect_equal(manual_num(res, "K_P_31"), 0.0004, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_NOBS_11"), 50)
})

test_that("spearman: manual example 2 two-variable tabular output on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "spearman mpg rep78",
      'display "S_N=" r(N)',
      'display "S_RHO=" r(rho)',
      'display "S_P=" r(p)',
      'display "S_RHO_21=" r(Rho)[2,1]',
      'display "S_P_21=" r(P)[2,1]',
      'display "S_NOBS_21=" r(Nobs)[2,1]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Number of observations\\s*=\\s+69\\s*$")
  expect_manual_output_match(res, "^\\s*Spearman's rho\\s*=\\s+0\\.3098\\s*$")
  expect_manual_output_match(res, "Test of H0: mpg and rep78 are independent")
  expect_manual_output_match(res, "^\\s*Prob\\s*=\\s+0\\.0098\\s*$")
  expect_equal(manual_num(res, "S_N"), 69)
  expect_equal(manual_num(res, "S_RHO"), 0.3098, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_P"), 0.0098, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_RHO_21"), 0.3098, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_P_21"), 0.0098, tolerance = 5e-5)
  expect_equal(manual_num(res, "S_NOBS_21"), 69)
})

test_that("spearman: manual example 2 matrix option on two variables", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "spearman mpg rep78, stats(rho) matrix"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of observations\\s*=\\s*69")
  expect_manual_output_match(res, "^\\s*mpg\\s+1\\.0000\\s*$")
  expect_manual_output_match(res, "^\\s*rep78\\s+0\\.3098\\s+1\\.0000\\s*$")
})

test_that("spearman: manual example 2 pw, stats(rho obs p), and star(0.01) on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "spearman mpg price rep78, pw stats(rho obs p) star(0.01)",
      'display "N_11=" r(Nobs)[1,1]',
      'display "N_21=" r(Nobs)[2,1]',
      'display "N_31=" r(Nobs)[3,1]',
      'display "RHO_21=" r(Rho)[2,1]',
      'display "RHO_31=" r(Rho)[3,1]',
      'display "RHO_32=" r(Rho)[3,2]',
      'display "P_31=" r(P)[3,1]',
      'display "P_32=" r(P)[3,2]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "min\\s*=\\s*69")
  expect_manual_output_match(res, "avg\\s*=\\s*71")
  expect_manual_output_match(res, "max\\s*=\\s*74")
  expect_manual_output_match(res, "price\\s+-0\\.5419\\*\\s+1\\.0000")
  expect_manual_output_match(res, "^\\s+74\\s+74\\s*$")
  expect_manual_output_match(res, "rep78\\s+0\\.3098\\*\\s+0\\.1028\\s+1\\.0000")
  expect_manual_output_match(res, "^\\s+69\\s+69\\s+69\\s*$")
  expect_manual_output_match(res, "^\\s+0\\.0098\\s+0\\.4000\\b")
  expect_equal(manual_num(res, "N_11"), 74)
  expect_equal(manual_num(res, "N_21"), 74)
  expect_equal(manual_num(res, "N_31"), 69)
  expect_equal(manual_num(res, "RHO_21"), -0.5419, tolerance = 5e-5)
  expect_equal(manual_num(res, "RHO_31"), 0.3098, tolerance = 5e-5)
  expect_equal(manual_num(res, "RHO_32"), 0.1028, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_31"), 0.0098, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_32"), 0.4000, tolerance = 5e-5)
})

test_that("spearman: manual example 2 ktau stats(taua taub score se p) bonferroni on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ktau mpg price rep78, stats(taua taub score se p) bonferroni",
      'display "K_N=" r(N)',
      'display "K_TAUA=" r(tau_a)',
      'display "K_TAUB=" r(tau_b)',
      'display "K_SCORE=" r(score)',
      'display "K_SE=" r(se_score)',
      'display "K_P=" r(p)',
      'display "K_P_31=" r(P)[3,1]',
      'display "K_P_32=" r(P)[3,2]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+0\\.9471")
  expect_manual_output_match(res, "2222\\.0000")
  expect_manual_output_match(res, "191\\.8600")
  expect_manual_output_match(res, "price\\s+-0\\.3973\\s+1\\.0000")
  expect_manual_output_match(res, "-0\\.4082\\s+1\\.0000")
  expect_manual_output_match(res, "-932\\.0000\\s+2346\\.0000")
  expect_manual_output_match(res, "192\\.4561\\s+193\\.0682")
  expect_manual_output_match(res, "rep78\\s+0\\.2076\\s+0\\.0648\\s+0\\.7136")
  expect_manual_output_match(res, "0\\.2525\\s+0\\.0767\\s+1\\.0000")
  expect_manual_output_match(res, "487\\.0000\\s+152\\.0000\\s+1674\\.0000")
  expect_manual_output_match(res, "181\\.7024\\s+182\\.2233\\s+172\\.2161")
  expect_manual_output_match(res, "^\\s+0\\.0224\\s+1\\.0000\\b")
  expect_equal(manual_num(res, "K_N"), 69)
  expect_equal(manual_num(res, "K_TAUA"), 0.0648, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_TAUB"), 0.0767, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_SCORE"), 152)
  expect_equal(manual_num(res, "K_SE"), 182.2233, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_P"), 1.0000, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_P_31"), 0.0224, tolerance = 5e-5)
  expect_equal(manual_num(res, "K_P_32"), 1.0000, tolerance = 5e-5)
})

test_that("spearman: manual example 3 exact Monte Carlo permutation test on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 1234",
      "spearman mpg gear_ratio if foreign == 1, exact",
      'display "EX_N=" r(N)',
      'display "EX_RHO=" r(rho)',
      'display "EX_P=" r(p)',
      'display "EX_PEX=" r(p_exact)',
      'display "EX_NPERM=" r(n_perm)',
      'display "EX_TYPE=" r(exact)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of observations\\s*=\\s+22")
  expect_manual_output_match(res, "Spearman's rho\\s*=\\s+0\\.4881")
  expect_manual_output_match(res, "Prob\\s*=\\s+0\\.0222")
  expect_manual_output_match(res, "Exact prob\\s*=\\s+0\\.0214\\s+\\(10,000 Monte Carlo permutations\\)")
  expect_equal(manual_num(res, "EX_N"), 22)
  expect_equal(manual_num(res, "EX_RHO"), 0.4881, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX_P"), 0.0222, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX_PEX"), 0.0214, tolerance = 5e-4)
  expect_equal(manual_num(res, "EX_NPERM"), 10000)
  expect_identical(manual_tag(res, "EX_TYPE"), "montecarlo")
})

test_that("spearman: manual example 3 exact(montecarlo, show) with 1,000,000 reps", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "spearman mpg gear_ratio if foreign == 1, exact(montecarlo, reps(1000000) dots(10000) rseed(1234) show)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Monte Carlo permutation results")
  expect_manual_output_match(res, "rho\\s+\\.4880642")
  expect_manual_output_match(res, "Exact prob\\s*=\\s+0\\.0230\\s+\\(1,000,000 Monte Carlo permutations\\)")
})

test_that("spearman: manual example 4 exact(enumerate) and tabulate on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "spearman mpg gear_ratio if foreign == 1 & mpg <= 24, exact(enumerate, dots(10000))"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "enumerating all 831,600 possible permutations")
  expect_manual_output_match(res, "Number of observations\\s*=\\s+11")
  expect_manual_output_match(res, "Spearman's rho\\s*=\\s+0\\.5636")
  expect_manual_output_match(res, "Prob\\s*=\\s+0\\.0722")
  expect_manual_output_match(res, "Exact prob\\s*=\\s+0\\.0747\\s+\\(enumerated all 831,600 permutations\\)")
})

test_that("spearman: manual example 4 tabulate mpg if foreign == 1 & mpg <= 24", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "tabulate mpg if foreign == 1 & mpg <= 24"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "14\\s+1\\s+9\\.09\\s+9\\.09")
  expect_manual_output_match(res, "17\\s+2\\s+18\\.18\\s+27\\.27")
  expect_manual_output_match(res, "18\\s+2\\s+18\\.18\\s+45\\.45")
  expect_manual_output_match(res, "21\\s+2\\s+18\\.18\\s+63\\.64")
  expect_manual_output_match(res, "23\\s+3\\s+27\\.27\\s+90\\.91")
  expect_manual_output_match(res, "24\\s+1\\s+9\\.09\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+11\\s+100\\.00")
})

test_that("spearman: R oracle cross-checks states2 and auto correlations", {
  states2 <- as.data.frame(haven::read_dta(manual_data_path("states2")))
  p_cor <- cor(states2[, c("mrgrate", "divorce_rate", "medage")])
  expect_equal(p_cor["divorce_rate", "mrgrate"], 0.7895, tolerance = 5e-5)
  expect_equal(p_cor["medage", "mrgrate"], 0.0011, tolerance = 5e-5)
  expect_equal(p_cor["medage", "divorce_rate"], -0.1526, tolerance = 5e-5)

  s_cor <- cor(states2[, c("mrgrate", "divorce_rate", "medage")], method = "spearman")
  expect_equal(s_cor["divorce_rate", "mrgrate"], 0.6933, tolerance = 5e-5)
  expect_equal(s_cor["medage", "mrgrate"], -0.4869, tolerance = 5e-5)
  expect_equal(s_cor["medage", "divorce_rate"], -0.2455, tolerance = 5e-5)

  k_cor <- cor(states2[, c("mrgrate", "divorce_rate", "medage")], method = "kendall")
  expect_equal(k_cor["divorce_rate", "mrgrate"], 0.5206, tolerance = 5e-5)
  expect_equal(k_cor["medage", "mrgrate"], -0.3544, tolerance = 5e-5)
  expect_equal(k_cor["medage", "divorce_rate"], -0.1728, tolerance = 5e-5)

  auto_df <- as.data.frame(manual_auto_df())
  expect_equal(cor(auto_df$mpg, auto_df$rep78, use = "complete.obs", method = "spearman"),
               0.3098, tolerance = 5e-5)
  expect_equal(cor(auto_df$mpg, auto_df$price, method = "spearman"),
               -0.5419, tolerance = 5e-5)
  expect_equal(cor(auto_df$price, auto_df$rep78, use = "complete.obs", method = "spearman"),
               0.1028, tolerance = 5e-5)
  af <- auto_df[auto_df$foreign == 1, ]
  expect_equal(cor(af$mpg, af$gear_ratio, method = "spearman"),
               0.4881, tolerance = 5e-5)
  af2 <- auto_df[auto_df$foreign == 1 & auto_df$mpg <= 24, ]
  expect_equal(cor(af2$mpg, af2$gear_ratio, method = "spearman"),
               0.5636, tolerance = 5e-5)
})
