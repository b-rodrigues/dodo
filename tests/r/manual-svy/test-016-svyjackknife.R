# Stata 19 Survey Data Reference Manual — svy jackknife
# https://www.stata.com/manuals/svysvyjackknife.pdf
#
# Examples 1-2: Leave-one-PSU-out jackknife on nhanes2 and replicate-weight
# jackknife (standard & mse) on nhanes2jknife, plus verified R oracles.

test_that("svyjackknife manual 016: examples 1-2 on nhanes2 and nhanes2jknife", {
  res <- run_manual_example(
    c(
      'display "EX1_SVY"',
      'use "nhanes2.dta", clear',
      "svyset",
      'display "EX1_JK"',
      "svy jackknife slope = _b[height], nodots: regress weight height",
      'display "EX1_NSTR=" e(N_strata)',
      'display "EX1_NPSU=" e(N_psu)',
      'display "EX1_REPS=" e(N_reps)',
      'display "EX1_DF=" e(df_r)',
      'display "EX2_SVY"',
      'use "nhanes2jknife.dta", clear',
      "svyset",
      'display "EX2_JK"',
      "svy jackknife slope = _b[height], nodots: regress weight height",
      'display "EX2_MSE"',
      "svy jackknife slope = _b[height], mse nodots: regress weight height"
    ),
    data = c("nhanes2", "nhanes2jknife")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1_JK", "EX2_SVY")
  expect_manual_num_approx(e1, "EX1_NSTR", 31, tol = 0)
  expect_manual_num_approx(e1, "EX1_NPSU", 62, tol = 0)
  expect_manual_num_approx(e1, "EX1_REPS", 62, tol = 0)
  expect_manual_num_approx(e1, "EX1_DF", 31, tol = 0)
  expect_manual_row_approx(e1, "^\\s*slope\\s+", c(0.8014753, 0.0160281, 50.00, 0.000, 0.7687858, 0.8341648), tol = 1e-4)

  e2s <- manual_section(res, "EX2_SVY", "EX2_JK")
  expect_manual_output_match(e2s, "VCE:\\s+jackknife")
  expect_manual_output_match(e2s, "jkw_1")

  e2 <- manual_section(res, "EX2_JK", "EX2_MSE")
  expect_manual_row_approx(e2, "^\\s*slope\\s+", c(0.8014753, 0.0160281, 50.00, 0.000, 0.7687858, 0.8341648), tol = 1e-4)

  e2m <- manual_section(res, "EX2_MSE")
  expect_manual_output_match(e2m, "Jknife \\*")
  expect_manual_row_approx(e2m, "^\\s*slope\\s+", c(0.8014753, 0.0160284, 50.00, 0.000, 0.7687852, 0.8341654), tol = 1e-4)
})

test_that("svyjackknife manual 016: R svrepdesign oracle on nhanes2jknife", {
  djk <- load_svy_dta("nhanes2jknife")
  jk_cols <- grep("^jkw_", names(djk), value = TRUE)
  des_var <- survey::svrepdesign(
    weights = ~finalwgt, repweights = djk[, jk_cols],
    type = "JK1", scale = 31 / 62, rscales = rep(1, 62),
    data = djk, mse = FALSE, combined.weights = TRUE
  )
  fit <- summary(survey::svyglm(weight ~ height, des_var))$coefficients

  res <- run_manual_example(
    c(
      'use "nhanes2jknife.dta", clear',
      "svy jackknife slope = _b[height], nodots: regress weight height",
      'display "R_B=" %16.10g _b[slope]',
      'display "R_SE=" %16.10g _se[slope]'
    ),
    data = "nhanes2jknife"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", fit["height", "Estimate"], tol = 1e-6)
  expect_manual_num_approx(res, "R_SE", fit["height", "Std. Error"], tol = 1e-5)
})
