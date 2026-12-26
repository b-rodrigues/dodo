# Stata 19 Base Reference Manual — exlogistic
# https://www.stata.com/manuals/rexlogistic.pdf
#
# Example 1 (hiv1.dta): logistic comparison, exlogistic coef, test(score),
#   and condvars(cd8).
# Example 2 (hiv_n.dta): binomial form with factor variables,
#   test(probability), saving(dist, replace), e(sufficient), e(n_possible),
#   expand + capture logistic error 2000, and inspecting dist.dta.
# Example 3 (inline data): constant-only model with estconstant,
#   ci proportions comparison, estat predict, and saving(binom).
# Example 4 (schizophrenia inline data from manual listing): stratified
#   analysis with [fw=f] and group(family), compared with expand + clogit.

test_that("exlogistic: manual example 1 exact coefficients, score tests, condvars, and stored e()", {
  res <- run_manual_example(
    c(
      'use "hiv1.dta", clear',
      "list in 1/5",
      "logistic hiv cd4 cd8, coef",
      "exlogistic hiv cd4 cd8, coef",
      'display "EX1_N=" e(N)',
      'display "EX1_SUMY=" e(sum_y)',
      'display "EX1_KIND=" e(k_indvars)',
      'display "EX1_KCOND=" e(k_condvars)',
      'display "EX1_CONDCONS=" e(condcons)',
      'display "EX1_MIDP=" e(midp)',
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_DEPVAR=" e(depvar)',
      'display "EX1_INDVARS=" e(indvars)',
      'display "EX1_LEVEL=" e(level)',
      'display "EX1_PROPS=" e(properties)',
      'display "EX1_NPOSS=" e(n_possible)',
      'display "EX1_B_CD4=" el(e(b),1,1)',
      'display "EX1_B_CD8=" el(e(b),1,2)',
      'display "EX1_SUFF_CD4=" el(e(sufficient),1,1)',
      'display "EX1_SUFF_CD8=" el(e(sufficient),1,2)',
      'display "EX1_PSUFF_CD4=" el(e(p_sufficient),1,1)',
      'display "EX1_PSUFF_CD8=" el(e(p_sufficient),1,2)',
      'display "EX1_SCORE_CD4=" el(e(scoretest),1,1)',
      'display "EX1_SCORE_CD8=" el(e(scoretest),1,2)',
      'display "EX1_PSCORE_CD4=" el(e(p_scoretest),1,1)',
      'display "EX1_PSCORE_CD8=" el(e(p_scoretest),1,2)',
      'display "EX1_CI_CD4_L=" el(e(ci),1,1)',
      'display "EX1_CI_CD4_U=" el(e(ci),2,1)',
      'display "EX1_CI_CD8_L=" el(e(ci),1,2)',
      'display "EX1_CI_CD8_U=" el(e(ci),2,2)',
      "exlogistic, test(score) coef",
      "exlogistic hiv cd4, condvars(cd8) coef",
      'display "EX1C_KIND=" e(k_indvars)',
      'display "EX1C_KCOND=" e(k_condvars)',
      'display "EX1C_CONDVARS=" e(condvars)'
    ),
    data = "hiv1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list in 1/5 (hiv1.dta).
  expect_manual_output_match(res, "1\\.\\s+Positive\\s+0\\s+0")
  expect_manual_output_match(res, "2\\.\\s+Negative\\s+0\\s+0")
  expect_manual_output_match(res, "3\\.\\s+Positive\\s+0\\s+2")
  expect_manual_output_match(res, "4\\.\\s+Positive\\s+1\\s+0")
  expect_manual_output_match(res, "5\\.\\s+Negative\\s+1\\s+0")

  # Logistic MLE comparison.
  expect_manual_output_match(res, "Logistic regression\\s+Number of obs\\s*=\\s+47")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s+15\\.75")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s+0\\.0004")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s+-20\\.751687")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s+0\\.2751")
  expect_manual_row_approx(res, "^\\s*cd4\\b", c(-2.541669, 0.8392231, -3.03, 0.002, -4.186517, -0.8968223), tol = 5e-3, label = "logistic cd4")
  expect_manual_row_approx(res, "^\\s*cd8\\b", c(1.658586, 0.821113, 2.02, 0.043, 0.0492344, 3.267938), tol = 5e-3, label = "logistic cd8")
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(0.5132389, 0.6809007, 0.75, 0.451, -0.8213019, 1.84778), tol = 5e-3, label = "logistic _cons")

  # Exact logistic enumeration log.
  expect_manual_output_match(res, "Enumerating sample-space combinations:")
  expect_manual_output_match(res, "Observation 1: Enumerations =\\s+2")
  expect_manual_output_match(res, "Observation 2: Enumerations =\\s+3")
  expect_manual_output_match(res, "Observation 46: Enumerations =\\s+601")
  expect_manual_output_match(res, "Observation 47: Enumerations =\\s+326")

  # Exact logistic CMLEs.
  expect_manual_output_match(res, "Exact logistic regression\\s+Number of obs\\s*=\\s+47")
  expect_manual_output_match(res, "Model score\\s*=\\s+13\\.34655")
  expect_manual_output_match(res, "Pr >= score\\s*=\\s+0\\.0006")
  expect_manual_output_match(res, "hiv\\s+Coefficient\\s+Suff\\.\\s+2\\*Pr\\(Suff\\.\\)\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*cd4\\s+(?=-2\\.38)", c(-2.387632, 10, 0.0004, -4.699633, -0.8221807), tol = 5e-4, label = "exlogistic cd4 suff")
  expect_manual_row_approx(res, "^\\s*cd8\\s+(?=1\\.59)", c(1.592366, 12, 0.0528, -0.0137905, 3.907876), tol = 5e-4, label = "exlogistic cd8 suff")

  # Conditional scores test replay.
  expect_manual_output_match(res, "hiv\\s+Coefficient\\s+Score\\s+Pr>=Score\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*cd4\\s+(?=-2\\.387632\\s+12\\.)", c(-2.387632, 12.88022, 0.0003, -4.699633, -0.8221807), tol = 5e-4, label = "exlogistic cd4 score")
  expect_manual_row_approx(res, "^\\s*cd8\\s+(?=1\\.592366\\s+4\\.)", c(1.592366, 4.604816, 0.0410, -0.0137905, 3.907876), tol = 5e-4, label = "exlogistic cd8 score")

  # Conditioning on cd8 leaves the cd4 estimate and interval unchanged.
  expect_gte(sum(grepl("cd4\\s+-2\\.387632\\s+10\\s+0\\.0004\\s+-4\\.699633\\s+-", res$lines)), 2L)

  # Stored e() results from Example 1.
  expect_equal(manual_num(res, "EX1_N"), 47)
  expect_equal(manual_num(res, "EX1_SUMY"), 14)
  expect_equal(manual_num(res, "EX1_KIND"), 2)
  expect_equal(manual_num(res, "EX1_KCOND"), 0)
  expect_equal(manual_num(res, "EX1_CONDCONS"), 1)
  expect_equal(manual_num(res, "EX1_MIDP"), 0)
  expect_identical(manual_tag(res, "EX1_CMD"), "exlogistic")
  expect_identical(manual_tag(res, "EX1_DEPVAR"), "hiv")
  expect_identical(manual_tag(res, "EX1_LEVEL"), "95")
  expect_identical(manual_tag(res, "EX1_PROPS"), "b")
  expect_equal(manual_num(res, "EX1_B_CD4"), -2.387632, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1_B_CD8"), 1.592366, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1_SUFF_CD4"), 10)
  expect_equal(manual_num(res, "EX1_SUFF_CD8"), 12)
  expect_equal(manual_num(res, "EX1_PSUFF_CD4"), 0.0004, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_PSUFF_CD8"), 0.0528, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_SCORE_CD4"), 12.88022, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_SCORE_CD8"), 4.604816, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_PSCORE_CD4"), 0.0003, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_PSCORE_CD8"), 0.0410, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX1_CI_CD4_L"), -4.699633, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1_CI_CD4_U"), -0.8221807, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1_CI_CD8_L"), -0.0137905, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1_CI_CD8_U"), 3.907876, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX1C_KIND"), 1)
  expect_equal(manual_num(res, "EX1C_KCOND"), 1)
  expect_identical(manual_tag(res, "EX1C_CONDVARS"), "cd8")
})

test_that("exlogistic: manual example 2a binomial form, sufficient statistics, and stored e()", {
  res <- run_manual_example(
    c(
      'use "hiv_n.dta", clear',
      "list",
      "exlogistic hiv ib2.cd4 ib2.cd8, binomial(n) test(probability) nolog",
      "matrix list e(sufficient)",
      'display "N_POSSIBLE=" e(n_possible)',
      'display "EX2_N=" e(N)',
      'display "EX2_SUMY=" e(sum_y)',
      'display "EX2_BINOM=" e(binomial)',
      'display "EX2_MUE1=" el(e(mue_indicators),1,1)',
      'display "EX2_MUE2=" el(e(mue_indicators),1,2)',
      'display "EX2_MUE3=" el(e(mue_indicators),1,3)',
      'display "EX2_MUE4=" el(e(mue_indicators),1,4)'
    ),
    data = "hiv_n"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list of hiv_n.dta (all 8 rows).
  expect_manual_output_match(res, "1\\.\\s+0\\s+2\\s+1\\s+1")
  expect_manual_output_match(res, "2\\.\\s+1\\s+2\\s+2\\s+2")
  expect_manual_output_match(res, "3\\.\\s+0\\s+0\\s+4\\s+7")
  expect_manual_output_match(res, "4\\.\\s+1\\s+1\\s+4\\s+12")
  expect_manual_output_match(res, "5\\.\\s+2\\s+2\\s+1\\s+3")
  expect_manual_output_match(res, "6\\.\\s+1\\s+0\\s+2\\s+7")
  expect_manual_output_match(res, "7\\.\\s+2\\s+0\\s+0\\s+2")
  expect_manual_output_match(res, "8\\.\\s+2\\s+1\\s+0\\s+13")

  # MUE notes.
  expect_manual_output_match(res, "note: CMLE estimate for 0\\.cd4 is \\+inf; computing MUE\\.")
  expect_manual_output_match(res, "note: CMLE estimate for 1\\.cd4 is \\+inf; computing MUE\\.")
  expect_manual_output_match(res, "note: CMLE estimate for 0\\.cd8 is -inf; computing MUE\\.")
  expect_manual_output_match(res, "note: CMLE estimate for 1\\.cd8 is -inf; computing MUE\\.")

  # Header & table.
  expect_manual_output_match(res, "Exact logistic regression\\s+Number of obs\\s*=\\s+47")
  expect_manual_output_match(res, "Binomial variable: n\\s+Model prob\\.\\s*=\\s+0\\.0000")
  expect_manual_output_match(res, "Pr <= prob\\.\\s*=\\s+0\\.0011")
  expect_manual_output_match(res, "hiv\\s+Odds ratio\\s+Prob\\.\\s+Pr<=Prob\\.\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*cd4\\s+(?=0\\.0007)", c(0.0007, 0.0055), tol = 5e-5, label = "cd4 term probtest")
  expect_manual_output_match(res, "0\\s+18\\.82831\\*\\s+0\\.0072\\s+0\\.0072\\s+1\\.714079\\s+\\+inf")
  expect_manual_output_match(res, "1\\s+11\\.53732\\*\\s+0\\.0064\\s+0\\.0105\\s+1\\.575285\\s+\\+inf")
  expect_manual_row_approx(res, "^\\s*cd8\\s+(?=0\\.0053)", c(0.0053, 0.0323), tol = 5e-5, label = "cd8 term probtest")
  expect_manual_output_match(res, "0\\s+\\.1056887\\*\\s+0\\.0290\\s+0\\.0290\\s+0\\s+1\\.072531")
  expect_manual_output_match(res, "1\\s+\\.0983388\\*\\s+0\\.0242\\s+0\\.0242\\s+0\\s+\\.9837203")
  expect_manual_output_match(res, "\\(\\*\\) median unbiased estimates \\(MUE\\)")

  # e(sufficient) and stored scalars/macros.
  expect_manual_output_match(res, "e\\(sufficient\\)\\[1,6\\]")
  expect_manual_output_match(res, "r1\\s+5\\s+8\\s+0\\s+6\\s+4\\s+0")
  expect_equal(manual_num(res, "N_POSSIBLE"), 1091475)
  expect_equal(manual_num(res, "EX2_N"), 47)
  expect_equal(manual_num(res, "EX2_SUMY"), 14)
  expect_identical(manual_tag(res, "EX2_BINOM"), "n")
  expect_equal(manual_num(res, "EX2_MUE1"), 1)
  expect_equal(manual_num(res, "EX2_MUE2"), 1)
  expect_equal(manual_num(res, "EX2_MUE3"), 1)
  expect_equal(manual_num(res, "EX2_MUE4"), 1)
})

test_that("exlogistic: manual example 2b saving(dist, replace) and conditional distribution checks", {
  res <- run_manual_example(
    c(
      'use "hiv_n.dta", clear',
      "exlogistic hiv ib2.cd4 ib2.cd8, binomial(n) test(probability) saving(dist, replace) nolog",
      "use dist, clear",
      "keep if _1_cd4==8 & _0_cd8==6 & _1_cd8==4",
      "list, sep(0)",
      'display "DIST_KEEP_N=" _N',
      "use dist, clear",
      "summarize _f_, meanonly",
      'display "DIST_SUM_STR=" %15.1f r(sum)',
      'display "DIST_SUM=" r(sum)'
    ),
    data = "hiv_n"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: saving distribution to file dist\\.dta\\.")
  expect_true(file.exists(file.path(res$workdir, "dist.dta")), info = "Expected dist.dta created by saving(dist, replace)")
  expect_manual_output_match(res, "\\(4,?139 observations deleted\\)")
  expect_equal(manual_num(res, "DIST_KEEP_N"), 6)
  expect_manual_output_match(res, "1\\.\\s+1668667\\s+0\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_manual_output_match(res, "2\\.\\s+18945542\\s+1\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_manual_output_match(res, "3\\.\\s+55801053\\s+2\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_manual_output_match(res, "4\\.\\s+55867350\\s+3\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_manual_output_match(res, "5\\.\\s+17423175\\s+4\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_manual_output_match(res, "6\\.\\s+1091475\\s+5\\s+8\\s+6\\s+4\\s+0\\s+0")
  expect_identical(manual_tag(res, "DIST_SUM_STR"), "341643774795.0")
  expect_equal(manual_num(res, "DIST_SUM"), 341643774795)
})

test_that("exlogistic: manual example 2c expand n and capture logistic returns r(2000)", {
  res <- run_manual_example(
    c(
      'use "hiv_n.dta", clear',
      "expand n",
      "capture logistic hiv ib2.cd4 ib2.cd8",
      'display "LOGISTIC_RC=" _rc'
    ),
    data = "hiv_n"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(39 observations created\\)")
  expect_equal(manual_num(res, "LOGISTIC_RC"), 2000)
})

test_that("exlogistic: manual example 3a ci proportions comparison", {
  res <- run_manual_example(
    c(
      "input y",
      "1",
      "0",
      "1",
      "0",
      "1",
      "1",
      "end",
      "ci proportions y",
      'display "CI_N=" r(N)',
      'display "CI_PROP=" r(proportion)',
      'display "CI_SE=" r(se)',
      'display "CI_LB=" r(lb)',
      'display "CI_UB=" r(ub)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Binomial exact")
  expect_manual_row_approx(res, "^\\s*y\\b", c(6, 0.6666667, 0.1924501, 0.2227781, 0.9567281), tol = 5e-6, label = "ci proportions y")
  expect_equal(manual_num(res, "CI_N"), 6)
  expect_equal(manual_num(res, "CI_PROP"), 2 / 3, tolerance = 1e-6)
  expect_equal(manual_num(res, "CI_SE"), 0.1924501, tolerance = 5e-6)
  expect_equal(manual_num(res, "CI_LB"), 0.2227781, tolerance = 5e-6)
  expect_equal(manual_num(res, "CI_UB"), 0.9567281, tolerance = 5e-6)
})

test_that("exlogistic: manual example 3b estconstant, estat predict, and saving(binom)", {
  # Note: the printed manual writes `use binom, replace`, which is a typo for `clear`.
  res <- run_manual_example(
    c(
      "input y",
      "1",
      "0",
      "1",
      "0",
      "1",
      "1",
      "end",
      "exlogistic y, estconstant nolog coef saving(binom)",
      'display "EX3_N=" e(N)',
      'display "EX3_SUMY=" e(sum_y)',
      'display "EX3_CONDCONS=" e(condcons)',
      'display "EX3_B=" el(e(b),1,1)',
      'display "EX3_SUFF=" el(e(sufficient),1,1)',
      'display "EX3_PSUFF=" el(e(p_sufficient),1,1)',
      'display "EX3_LB=" el(e(ci),1,1)',
      'display "EX3_UB=" el(e(ci),2,1)',
      "estat predict",
      "use binom, clear",
      "list, sep(0)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # exlogistic constant-only model.
  expect_manual_output_match(res, "note: saving distribution to file binom\\.dta\\.")
  expect_manual_output_match(res, "Exact logistic regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s+6")
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(0.6931472, 4, 0.6875, -1.24955, 3.096017), tol = 5e-5, label = "exlogistic _cons")
  expect_equal(manual_num(res, "EX3_N"), 6)
  expect_equal(manual_num(res, "EX3_SUMY"), 4)
  expect_equal(manual_num(res, "EX3_CONDCONS"), 0)
  expect_equal(manual_num(res, "EX3_B"), log(2), tolerance = 5e-6)
  expect_equal(manual_num(res, "EX3_SUFF"), 4)
  expect_equal(manual_num(res, "EX3_PSUFF"), 0.6875, tolerance = 1e-6)
  expect_equal(manual_num(res, "EX3_LB"), -1.24955, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX3_UB"), 3.096017, tolerance = 5e-5)

  # estat predict.
  expect_manual_row_approx(res, "^\\s*Probability\\b", c(0.6667, 0.1925, 0.2228, 0.9567), tol = 5e-5, label = "estat predict")

  # binom.dta contents.
  expect_true(file.exists(file.path(res$workdir, "binom.dta")), info = "Expected binom.dta created by saving(binom)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+0")
  expect_manual_output_match(res, "2\\.\\s+6\\s+1")
  expect_manual_output_match(res, "3\\.\\s+15\\s+2")
  expect_manual_output_match(res, "4\\.\\s+20\\s+3")
  expect_manual_output_match(res, "5\\.\\s+15\\s+4")
  expect_manual_output_match(res, "6\\.\\s+6\\s+5")
  expect_manual_output_match(res, "7\\.\\s+1\\s+6")
})

test_that("exlogistic: manual example 4a stratified group() with fweights", {
  # Exact 22-row schizophrenia dataset from Stata 19 [R] exlogistic p. 14 (offline-safe).
  res <- run_manual_example(
    c(
      "input byte family byte BCindex byte schizo byte f",
      "1  6 0 1",
      "1  7 0 1",
      "1  3 0 2",
      "1  2 0 3",
      "1  5 0 1",
      "1  0 0 1",
      "1 15 1 1",
      "2  2 1 1",
      "2  0 0 1",
      "3  2 0 1",
      "3  9 1 1",
      "3  1 0 1",
      "4  2 1 1",
      "4  0 0 4",
      "5  3 1 1",
      "5  6 0 1",
      "5  0 1 1",
      "6  3 0 1",
      "6  0 1 1",
      "6  0 0 2",
      "7  2 0 1",
      "7  6 1 1",
      "end",
      "list, sepby(family)",
      "exlogistic schizo BCindex [fw=f], group(family) test(score) coef",
      'display "EX4_N=" e(N)',
      'display "EX4_KGROUPS=" e(k_groups)',
      'display "EX4_GROUPVAR=" e(groupvar)',
      'display "EX4_WTYPE=" e(wtype)',
      'display "EX4_B=" el(e(b),1,1)',
      'display "EX4_SCORE=" el(e(scoretest),1,1)',
      'display "EX4_PSCORE=" el(e(p_scoretest),1,1)',
      'display "EX4_CI_L=" el(e(ci),1,1)',
      'display "EX4_CI_U=" el(e(ci),2,1)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Enumeration log.
  expect_manual_output_match(res, "Enumerating sample-space combinations:")
  expect_manual_output_match(res, "Observation 1: Enumerations =\\s+2")
  expect_manual_output_match(res, "Observation 21: Enumerations =\\s+72")
  expect_manual_output_match(res, "Observation 22: Enumerations =\\s+40")

  # Stratified exlogistic output.
  expect_manual_output_match(res, "Exact logistic regression\\s+Number of obs\\s*=\\s+29")
  expect_manual_output_match(res, "Group variable: family\\s+Number of groups\\s*=\\s+7")
  expect_manual_output_match(res, "min\\s*=\\s+2")
  expect_manual_output_match(res, "avg\\s*=\\s+4\\.1")
  expect_manual_output_match(res, "max\\s*=\\s+10")
  expect_manual_output_match(res, "Model score\\s*=\\s+6\\.328033")
  expect_manual_output_match(res, "Pr >= score\\s*=\\s+0\\.0167")
  expect_manual_output_match(res, "schizo\\s+Coefficient\\s+Score\\s+Pr>=Score\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*BCindex\\s+(?=\\.3251|0\\.3251)", c(0.3251178, 6.328033, 0.0167, 0.0223423, 0.7408832), tol = 5e-5, label = "exlogistic BCindex")

  # Stored e() results.
  expect_equal(manual_num(res, "EX4_N"), 29)
  expect_equal(manual_num(res, "EX4_KGROUPS"), 7)
  expect_identical(manual_tag(res, "EX4_GROUPVAR"), "family")
  expect_identical(manual_tag(res, "EX4_WTYPE"), "fweight")
  expect_equal(manual_num(res, "EX4_B"), 0.3251178, tolerance = 5e-6)
  expect_equal(manual_num(res, "EX4_SCORE"), 6.328033, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX4_PSCORE"), 0.0167, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX4_CI_L"), 0.0223423, tolerance = 5e-5)
  expect_equal(manual_num(res, "EX4_CI_U"), 0.7408832, tolerance = 5e-5)
})

test_that("exlogistic: manual example 4b expand f and clogit comparison", {
  res <- run_manual_example(
    c(
      "input byte family byte BCindex byte schizo byte f",
      "1  6 0 1",
      "1  7 0 1",
      "1  3 0 2",
      "1  2 0 3",
      "1  5 0 1",
      "1  0 0 1",
      "1 15 1 1",
      "2  2 1 1",
      "2  0 0 1",
      "3  2 0 1",
      "3  9 1 1",
      "3  1 0 1",
      "4  2 1 1",
      "4  0 0 4",
      "5  3 1 1",
      "5  6 0 1",
      "5  0 1 1",
      "6  3 0 1",
      "6  0 1 1",
      "6  0 0 2",
      "7  2 0 1",
      "7  6 1 1",
      "end",
      "expand f",
      "clogit schizo BCindex, group(family) nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(7 observations created\\)")
  expect_manual_output_match(res, "note: multiple positive outcomes within groups encountered\\.")
  expect_manual_output_match(res, "Conditional \\(fixed-effects\\) logistic regression\\s+Number of obs\\s*=\\s+29")
  expect_manual_output_match(res, "LR chi2\\(1\\)\\s*=\\s+5\\.20")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s+0\\.0226")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s+-6\\.2819819")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s+0\\.2927")
  expect_manual_row_approx(res, "^\\s*BCindex\\b", c(0.3251178, 0.1678981, 1.94, 0.053, -0.0039565, 0.654192), tol = 5e-4, label = "clogit BCindex")
})

test_that("exlogistic: R oracle confirms the data and asymptotic comparison model", {
  hiv1 <- as.data.frame(haven::read_dta(manual_data_path("hiv1")))
  expect_equal(nrow(hiv1), 47)
  fit <- glm(hiv ~ cd4 + cd8, data = hiv1, family = binomial())
  # Order (Intercept) last to match Stata's output order.
  expect_equal(unname(coef(fit)[c("cd4", "cd8", "(Intercept)")]),
               c(-2.541669, 1.658586, 0.5132389), tolerance = 5e-5)
  expect_equal(as.numeric(logLik(fit)), -20.751687, tolerance = 5e-6)

  hiv_n <- as.data.frame(haven::read_dta(manual_data_path("hiv_n")))
  expect_equal(nrow(hiv_n), 8)
  expect_equal(sum(hiv_n$n), 47)
  expect_equal(sum(hiv_n$hiv), 14)
  expect_equal(choose(47, 14), 341643774795)
})
