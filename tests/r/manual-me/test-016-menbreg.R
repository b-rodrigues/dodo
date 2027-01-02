# Stata 19 Multilevel Mixed-Effects Reference Manual — menbreg
# https://www.stata.com/manuals/memenbreg.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept Poisson vs negative binomial + lrtest (drvisits.dta)
# - Example 2: Three-level random-intercept model (melanoma.dta)

test_that("ME manual 016 menbreg: Example 1 drvisits.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "drvisits.dta", clear',
      'display "POIS_BEGIN"',
      'mepoisson numvisit reform age educ married badh loginc || id:, irr',
      'estimates store mepoisson',
      'display "NB_BEGIN"',
      'menbreg numvisit reform age educ married badh loginc || id:, irr',
      'display "LR_BEGIN"',
      'lrtest mepoisson ., force'
    ),
    data = "drvisits"
  )

  expect_identical(res$status, 0L, info = res$output)

  pois <- manual_section(res, "POIS_BEGIN", "NB_BEGIN")
  expect_manual_output_match(pois, "Mixed-effects Poisson regression\\s+Number of obs\\s*=\\s*2,227")
  expect_manual_row_approx(pois, "Number of groups\\s*=", 1518, tol = 0, label = "pois groups")
  expect_manual_row_approx(pois, "Wald chi2\\(6\\)\\s*=", 249.37, tol = 1.0, label = "pois Wald")
  expect_manual_row_approx(pois, "Log likelihood\\s*=", -4645.7371, tol = 0.05, label = "pois ll")
  expect_manual_row_approx(pois, "^\\s*reform\\s+", c(0.9517026, 0.0309352, -1.52, 0.128), tol = 2e-3, label = "pois reform")
  expect_manual_row_approx(pois, "^\\s*badh\\s+", c(2.471857, 0.151841, 14.73, 0.000), tol = 3e-3, label = "pois badh")
  expect_manual_row_approx(pois, "var\\(_cons\\)", c(0.8177932, 0.0503902), tol = 5e-3, label = "pois var")
  expect_manual_row_approx(pois, "chibar2\\(01\\)\\s*=", 2593.97, tol = 1.0, label = "pois chibar2")

  nb <- manual_section(res, "NB_BEGIN", "LR_BEGIN")
  expect_manual_output_match(nb, "Mixed-effects nbinomial regression\\s+Number of obs\\s*=\\s*2,227")
  expect_manual_output_match(nb, "Overdispersion:\\s+mean")
  expect_manual_row_approx(nb, "Wald chi2\\(6\\)\\s*=", 237.35, tol = 1.0, label = "nb Wald")
  expect_manual_row_approx(nb, "Log likelihood\\s*=", -4513.1853, tol = 0.05, label = "nb ll")
  expect_manual_row_approx(nb, "^\\s*reform\\s+", c(0.9008536, 0.042022, -2.24, 0.025), tol = 2e-3, label = "nb reform")
  expect_manual_row_approx(nb, "^\\s*age\\s+", c(1.003593, 0.0028206, 1.28, 0.202), tol = 2e-3, label = "nb age")
  expect_manual_row_approx(nb, "^\\s*badh\\s+", c(3.043562, 0.2366182, 14.32, 0.000), tol = 5e-3, label = "nb badh")
  expect_manual_row_approx(nb, "/lnalpha\\s+", c(-0.7962692, 0.1190614), tol = 5e-3, label = "nb lnalpha")
  expect_manual_row_approx(nb, "var\\(_cons\\)", c(0.4740088, 0.0582404), tol = 5e-3, label = "nb var")
  expect_manual_row_approx(nb, "chibar2\\(01\\)\\s*=", 98.28, tol = 0.5, label = "nb chibar2")

  lr <- manual_section(res, "LR_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(1\\)\\s*=", 265.10, tol = 0.5, label = "lrtest chi2")
})

test_that("ME manual 016 menbreg: Example 2 melanoma.dta 3-level matches manual", {
  res <- run_manual_example(
    c(
      'use "melanoma.dta", clear',
      'menbreg deaths uv, exposure(expected) || nation: || region:'
    ),
    data = "melanoma"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects nbinomial regression\\s+Number of obs\\s*=\\s*354")
  expect_manual_row_approx(res, "^\\s*nation\\s+", c(9, 3, 39.3, 95), tol = 0.1, label = "nation group")
  expect_manual_row_approx(res, "^\\s*region\\s+", c(78, 1, 4.5, 13), tol = 0.1, label = "region group")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 8.73, tol = 0.1, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1086.3902, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*uv\\s+", c(-0.0335933, 0.0113725, -2.95, 0.003), tol = 2e-3, label = "uv")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.0790606, 0.1295931, -0.61, 0.542), tol = 3e-3, label = "_cons")
  expect_manual_row_approx(res, "/lnalpha\\s+", c(-4.182603, 0.3415036), tol = 1e-2, label = "lnalpha")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.1283614, 0.0678971), tol = 3e-3, occurrence = 1L, label = "nation var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0401818, 0.0104855), tol = 2e-3, occurrence = 2L, label = "region var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 232.29, tol = 0.5, label = "LR chi2")
})
