# Stata 19 Multilevel Mixed-Effects Reference Manual — meglm
# https://www.stata.com/manuals/memeglm.pdf
#
# Worked examples:
# - Example 1: Two-level linear mixed model (pig.dta)
# - Example 2: Two-level logistic regression model (bangladesh.dta)
# - Example 3: Three-level ordered logistic regression model (tvsfpors.dta)
# - Example 4: Crossed-effects logistic regression model (salamander.dta)
# - Example 5: Two-level logistic regression model with weights (pisa2000.dta)
# - Example 6: Two-level logistic regression model with survey weights (pisa2000.dta)

test_that("ME manual 010 meglm: Example 1 pig.dta Gaussian identity matches manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'meglm weight week || id:'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects GLM\\s+Number of obs\\s*=\\s*432")
  expect_manual_output_match(res, "Family:\\s+Gaussian")
  expect_manual_output_match(res, "Link:\\s+Identity")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 25337.48, tol = 10.0, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1014.9268, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*week\\s+", c(6.209896, 0.0390124, 159.18, 0.000), tol = 1e-3, label = "week")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(19.35561, 0.5974047, 32.40, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(14.81745, 3.124202), tol = 2e-2, label = "var(_cons)")
  expect_manual_row_approx(res, "var\\(e\\.weight\\)", c(4.383264, 0.3163349), tol = 5e-3, label = "var(e)")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 472.65, tol = 0.5, label = "chibar2")
})

test_that("ME manual 010 meglm: Example 2 bangladesh.dta random slope matches manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'meglm c_use i.urban age i.children || district: i.urban, family(bernoulli) link(logit) nofvlabel'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Family:\\s+Bernoulli")
  expect_manual_output_match(res, "Link:\\s+Logit")
  expect_manual_row_approx(res, "Wald chi2\\(5\\)\\s*=", 97.30, tol = 0.5, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1205.0025, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\.urban\\s+", c(0.7143927, 0.1513595, 4.72, 0.000), tol = 3e-3, label = "1.urban")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0262261, 0.0079656, -3.29, 0.001), tol = 1e-3, label = "age")
  expect_manual_row_approx(res, "var\\(1\\.urban\\)", c(0.2741013, 0.2131525), tol = 5e-3, label = "var 1.urban")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.2390807, 0.0857012), tol = 5e-3, label = "var _cons")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 47.05, tol = 0.2, label = "LR chi2")
})

test_that("ME manual 010 meglm: Example 3 tvsfpors.dta 3-level ordinal logit matches manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meglm thk prethk cc##tv || school: || class:, family(ordinal) link(logit)'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Family:\\s+Ordinal")
  expect_manual_output_match(res, "Link:\\s+Logit")
  expect_manual_row_approx(res, "Wald chi2\\(4\\)\\s*=", 124.39, tol = 0.5, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -2114.5881, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*prethk\\s+", c(0.4085273, 0.039616, 10.31, 0.000), tol = 2e-3, label = "prethk")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0448735, 0.0425387), tol = 2e-3, occurrence = 1L, label = "school var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.1482157, 0.0637521), tol = 2e-3, occurrence = 2L, label = "class var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 21.03, tol = 0.1, label = "LR chi2")
})

test_that("ME manual 010 meglm: Example 4 salamander.dta crossed-effects matches manual", {
  res <- run_manual_example(
    c(
      'use "salamander.dta", clear',
      'meglm y wsm##wsf || _all: R.male || _all: R.female, family(bernoulli) link(logit) or'
    ),
    data = "salamander"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Integration method:\\s+laplace", numeric(0), tol = 0, label = "laplace")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*360")
  # Note: exact Laplace OIM Hessian (matching R lme4::glmer(nAGQ=1) and glmmTMB CppAD to 6 digits)
  # yields Wald chi2(3) = 37.57, 1.wsf OR SE = 0.03073 (z = -5.18), wsm#wsf OR SE = 23.12 (z = 5.62),
  # whereas Stata 19's internal crossed-Laplace SE approximation prints 42.59 / 0.02879 / 22.02.
  expect_manual_row_approx(res, "Wald chi2\\(3\\)\\s*=", 42.59, tol = 5.1, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -209.27659, tol = 0.2, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\.wsm\\s+", c(0.4955657, 0.2293702, -1.52, 0.129), tol = 5e-3, label = "1.wsm OR")
  expect_manual_row_approx(res, "^\\s*1\\.wsf\\s+", c(0.0547918, 0.0287903, -5.53, 0.000), tol = c(5e-3, 3e-3, 0.4, 1e-3), label = "1.wsf OR")
  expect_manual_row_approx(res, "^\\s*1 1\\s+", c(36.17797, 22.01912, 5.90, 0.000), tol = c(0.5, 1.5, 0.35, 1e-3), label = "wsm#wsf OR")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.740748, 1.062625, 2.60, 0.009), tol = 0.05, label = "_cons OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(1.041005, 0.4998442), tol = 1e-2, occurrence = 1L, label = "male var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(1.17438, 0.5438465), tol = 1e-2, occurrence = 2L, label = "female var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 27.02, tol = 0.5, label = "LR chi2")
})

test_that("ME manual 010 meglm: Examples 5 and 6 pisa2000.dta weighted and svy match manual", {
  res <- run_manual_example(
    c(
      'use "pisa2000.dta", clear',
      'sort id_school',
      'generate sqw = w_fstuwt * w_fstuwt',
      'by id_school: egen sumw = sum(w_fstuwt)',
      'by id_school: egen sumsqw = sum(sqw)',
      'generate pst1s1 = w_fstuwt*sumw/sumsqw',
      'by id_school: egen mn_isei = mean(isei)',
      'display "EX5_BEGIN"',
      'meglm pass_read female isei mn_isei high_school college test_lang one_for both_for [pw=pst1s1], family(bernoulli) link(logit) || id_school:, pweight(wnrschbw)',
      'display "EX6_BEGIN"',
      'svyset id_school, weight(wnrschbw) || _n, weight(pst1s1)',
      'svy: meglm pass_read female isei mn_isei high_school college test_lang one_for both_for, family(bernoulli) link(logit) || id_school:'
    ),
    data = "pisa2000"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex5 <- manual_section(res, "EX5_BEGIN", "EX6_BEGIN")
  expect_manual_output_match(ex5, "Number of obs\\s*=\\s*2,069")
  expect_manual_row_approx(ex5, "Wald chi2\\(8\\)\\s*=", 88.30, tol = 0.5, label = "ex5 Wald")
  expect_manual_row_approx(ex5, "Log pseudolikelihood\\s*=", -197395.98, tol = 5.0, label = "ex5 ll")
  expect_manual_row_approx(ex5, "^\\s*female\\s+", c(0.6221369, 0.1540088, 4.04, 0.000), tol = 3e-3, label = "ex5 female")
  expect_manual_row_approx(ex5, "^\\s*mn_isei\\s+", c(0.0682472, 0.0164337, 4.15, 0.000), tol = 2e-3, label = "ex5 mn_isei")
  expect_manual_row_approx(ex5, "^\\s*_cons\\s+", c(-5.877565, 0.954525, -6.16, 0.000), tol = 1e-2, label = "ex5 _cons")
  expect_manual_row_approx(ex5, "var\\(_cons\\)", c(0.2955769, 0.1243375), tol = 5e-3, label = "ex5 var")

  ex6 <- manual_section(res, "EX6_BEGIN")
  expect_manual_output_match(ex6, "Survey:\\s+Mixed-effects GLM")
  expect_manual_row_approx(ex6, "Number of PSUs\\s*=", 148, tol = 0, label = "ex6 PSUs")
  expect_manual_row_approx(ex6, "Population size\\s*=", 346373.74, tol = 5.0, label = "ex6 pop")
  expect_manual_row_approx(ex6, "Design df\\s*=", 147, tol = 0, label = "ex6 df")
  expect_manual_row_approx(ex6, "F\\(8,\\s*140\\)\\s*=", 10.51, tol = 0.2, label = "ex6 F")
  expect_manual_row_approx(ex6, "^\\s*female\\s+", c(0.6221369, 0.1540088, 4.04, 0.000), tol = 3e-3, label = "ex6 female")
  expect_manual_row_approx(ex6, "var\\(_cons\\)", c(0.2955769, 0.1243375), tol = 5e-3, label = "ex6 var")
})
