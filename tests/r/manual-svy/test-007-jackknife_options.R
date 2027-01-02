# Stata 19 Survey Data Reference Manual — jackknife_options
# https://www.stata.com/manuals/svyjackknife_options.pdf
#
# Tests all documented jackknife_options: mse, nodots, dots(#),
# saving(..., replace double), keep, verbose, noisily, title(), nodrop, reject().

test_that("jackknife_options manual 007: mse, nodots, dots, saving, keep, title, reject", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      'display "JK_OPTS"',
      'svy jackknife slope=_b[height], dots(20) title("Custom JK") keep saving("jk_reps.dta", replace double) verbose: regress weight height',
      'display "JK_B=" %16.10g _b[slope]',
      'display "JK_SE=" %16.10g _se[slope]',
      'display "JK_REPS=" e(N_reps)',
      'display "JK_MSE"',
      "svy jackknife slope=_b[height], mse nodots: regress weight height",
      'display "JK_MSE_SE=" %16.10g _se[slope]',
      'display "JK_REJ"',
      "svy jackknife slope=_b[height], reject(_b[height]<0) nodots nodrop eclass: regress weight height",
      'display "JK_MIS=" e(N_misreps)',
      'display "SAVED_CHECK"',
      'use "jk_reps.dta", clear',
      'display "SAVED_N=" _N'
    ),
    data = "nhanes2"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Custom JK")
  expect_manual_num_approx(res, "JK_B", 0.8014753, tol = 1e-5)
  expect_manual_num_approx(res, "JK_SE", 0.0160281, tol = 1e-5)
  expect_manual_num_approx(res, "JK_REPS", 62, tol = 0)
  expect_manual_output_match(res, "Jknife \\*")
  expect_manual_num_approx(res, "JK_MSE_SE", 0.0160284, tol = 1e-5)
  expect_manual_num_approx(res, "JK_MIS", 0, tol = 0)
  expect_manual_num_approx(res, "SAVED_N", 62, tol = 0)
})

test_that("jackknife_options manual 007: R oracle verifies JK1 mse on nhanes2jknife", {
  djk <- load_svy_dta("nhanes2jknife")
  jk_cols <- grep("^jkw_", names(djk), value = TRUE)
  des_mse <- survey::svrepdesign(
    weights = ~finalwgt, repweights = djk[, jk_cols],
    type = "JK1", scale = 31 / 62, rscales = rep(1, 62),
    data = djk, mse = TRUE, combined.weights = TRUE
  )
  fit <- summary(survey::svyglm(weight ~ height, des_mse))$coefficients

  res <- run_manual_example(
    c(
      'use "nhanes2jknife.dta", clear',
      "svy jackknife slope=_b[height], mse nodots: regress weight height",
      'display "R_B=" %16.10g _b[slope]',
      'display "R_SE=" %16.10g _se[slope]'
    ),
    data = "nhanes2jknife"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", fit["height", "Estimate"], tol = 1e-6)
  expect_manual_num_approx(res, "R_SE", fit["height", "Std. Error"], tol = 1e-5)
})
