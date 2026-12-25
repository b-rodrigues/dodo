# Stata 19 Base Reference Manual — exlogistic
# https://www.stata.com/manuals/rexlogistic.pdf
#
# Example 1 fits exact logistic regression on hiv1.dta and compares it with
# asymptotic logistic regression:
#   logistic hiv cd4 cd8, coef
#   exlogistic hiv cd4 cd8, coef
#   exlogistic, test(score) coef
#   exlogistic hiv cd4, condvars(cd8) coef
#
# Example 2 uses the binomial-form hiv_n.dta with factor variables and
# test(probability).

test_that("exlogistic: manual example 1 exact coefficients, score tests, and condvars", {
  res <- run_manual_example(
    c(
      'use "hiv1.dta", clear',
      "list hiv cd4 cd8 in 1/5",
      "logistic hiv cd4 cd8, coef",
      "exlogistic hiv cd4 cd8, coef",
      "exlogistic, test(score) coef",
      "exlogistic hiv cd4, condvars(cd8) coef"
    ),
    data = "hiv1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Logistic MLE comparison.
  expect_manual_output_match(res, "Logistic regression\\s+Number of obs =\\s+47")
  expect_manual_output_match(res, "Log likelihood = -20\\.751687")
  expect_manual_output_match(res, "cd4\\s+-2\\.541669\\s+\\.8392231\\s+-3\\.03\\s+0\\.002\\s+-4\\.186517\\s+-\\s*\\.8968223")
  expect_manual_output_match(res, "cd8\\s+1\\.658586\\s+\\.821113\\s+2\\.02\\s+0\\.043\\s+\\.0492344\\s+3\\.267938")
  expect_manual_output_match(res, "_cons\\s+\\.5132389\\s+\\.6809007\\s+0\\.75\\s+0\\.451\\s+-\\s*\\.8213019\\s+1\\.84778")

  # Exact logistic CMLEs.
  expect_manual_output_match(res, "Exact logistic regression\\s+Number of obs =\\s+47")
  expect_manual_output_match(res, "Model score\\s+=\\s+13\\.34655")
  expect_manual_output_match(res, "Pr >= score\\s+=\\s+0\\.0006")
  expect_manual_output_match(res, "cd4\\s+-2\\.387632\\s+10\\s+0\\.0004\\s+-4\\.699633\\s+-\\s*\\.8221807")
  expect_manual_output_match(res, "cd8\\s+1\\.592366\\s+12\\s+0\\.0528\\s+-\\s*\\.0137905\\s+3\\.907876")

  # Conditional scores test.
  expect_manual_output_match(res, "cd4\\s+-2\\.387632\\s+12\\.88022\\s+0\\.0003\\s+-4\\.699633\\s+-\\s*\\.8221807")
  expect_manual_output_match(res, "cd8\\s+1\\.592366\\s+4\\.604816\\s+0\\.0410\\s+-\\s*\\.0137905\\s+3\\.907876")

  # Conditioning on cd8 leaves the cd4 estimate and interval unchanged.
  expect_gte(sum(grepl("cd4\\s+-2\\.387632\\s+10\\s+0\\.0004\\s+-4\\.699633\\s+-", res$lines)), 2L)
})

test_that("exlogistic: manual example 2 binomial form, sufficient statistics, and n_possible", {
  res <- run_manual_example(
    c(
      'use "hiv_n.dta", clear',
      "list",
      "exlogistic hiv ib2.cd4 ib2.cd8, binomial(n) test(probability) nolog",
      "matrix list e(sufficient)",
      'display "N_POSSIBLE=" e(n_possible)'
    ),
    data = "hiv_n"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exact logistic regression\\s+Number of obs =\\s+47")
  expect_manual_output_match(res, "Binomial variable: n\\s+Model prob\\.\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Pr <= prob\\.\\s+=\\s+0\\.0011")
  expect_manual_output_match(res, "0\\s+18\\.82831\\*\\s+0\\.0072\\s+0\\.0072\\s+1\\.714079\\s+\\+inf")
  expect_manual_output_match(res, "1\\s+11\\.53732\\*\\s+0\\.0064\\s+0\\.0105\\s+1\\.575285\\s+\\+inf")
  expect_manual_output_match(res, "0\\s+\\.1056887\\*\\s+0\\.0290\\s+0\\.0290\\s+0\\s+1\\.072531")
  expect_manual_output_match(res, "1\\s+\\.0983388\\*\\s+0\\.0242\\s+0\\.0242\\s+0\\s+\\.9837203")
  expect_manual_output_match(res, "e\\(sufficient\\)\\[1,6\\]")
  expect_manual_output_match(res, "r1\\s+5\\s+8\\s+0\\s+6\\s+4\\s+0")
  expect_equal(manual_num(res, "N_POSSIBLE"), 1091475)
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
