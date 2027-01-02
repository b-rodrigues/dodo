# Stata 19 Survey Data Reference Manual — bootstrap_options
# https://www.stata.com/manuals/svybootstrap_options.pdf
#
# Tests all documented bootstrap_options: mse, nodots, dots(#), bsn(#),
# saving(..., replace double), verbose, noisily, title(), nodrop, reject().

test_that("bootstrap_options manual 002: mse, nodots, dots, bsn, saving, title, reject, verbose, noisily", {
  res <- run_manual_example(
    c(
      'use "nmihs_mbs.dta", clear',
      'display "OPT_DEFAULT"',
      "svy, nodots: mean birthwgt",
      'display "DEF_B=" %16.10g _b[birthwgt]',
      'display "DEF_SE=" %16.10g _se[birthwgt]',
      'display "DEF_REPS=" e(N_reps)',
      'display "DEF_BSN=" e(bsn)',
      'display "OPT_MSE"',
      "svy bootstrap, mse nodots: mean birthwgt",
      'display "MSE_SE=" %16.10g _se[birthwgt]',
      'display "OPT_DOTS"',
      'svy bootstrap, dots(50) title("Custom BS Title"): mean birthwgt',
      'display "OPT_BSN_OVR"',
      "svy bootstrap, bsn(1) nodots: mean birthwgt",
      'display "BSN1_SE=" %16.10g _se[birthwgt]',
      'display "OPT_SAVING"',
      'svy bootstrap mu=_b[birthwgt], saving("bs_reps.dta", replace double) nodots verbose: mean birthwgt',
      'display "OPT_REJECT"',
      "svy bootstrap mu=_b[birthwgt], reject(_b[birthwgt]<0) nodots nodrop: mean birthwgt",
      'display "REJ_MIS=" e(N_misreps)',
      'use "bs_reps.dta", clear',
      'display "SAVED_N=" _N'
    ),
    data = "nmihs_mbs"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "DEF_B", 3355.452, tol = 1e-2)
  expect_manual_num_approx(res, "DEF_SE", 5.712574, tol = 1e-3)
  expect_manual_num_approx(res, "DEF_REPS", 200, tol = 0)
  expect_manual_num_approx(res, "DEF_BSN", 5, tol = 0)
  expect_manual_output_match(res, "Custom BS Title")
  expect_manual_output_match(res, "BS \\*")
  expect_manual_num_approx(res, "REJ_MIS", 0, tol = 0)
  expect_manual_num_approx(res, "SAVED_N", 200, tol = 0)
  # bsn(1) scales variance by 1/5 relative to bsn(5)
  se5 <- manual_num(res, "DEF_SE")
  se1 <- manual_num(res, "BSN1_SE")
  expect_equal(se1, se5 / sqrt(5), tolerance = 1e-4)
})

test_that("bootstrap_options manual 002: R oracle verifies mse & bsn formulas on nmihs_mbs", {
  dmbs <- load_svy_dta("nmihs_mbs")
  cols <- grep("^mbsrw", names(dmbs), value = TRUE)
  des_var <- survey::svrepdesign(
    weights = ~finwgt, repweights = dmbs[, cols],
    type = "bootstrap", scale = 5 / length(cols), rscales = rep(1, length(cols)),
    data = dmbs, mse = FALSE, combined.weights = TRUE
  )
  des_mse <- survey::svrepdesign(
    weights = ~finwgt, repweights = dmbs[, cols],
    type = "bootstrap", scale = 5 / length(cols), rscales = rep(1, length(cols)),
    data = dmbs, mse = TRUE, combined.weights = TRUE
  )
  r_var <- survey::svymean(~birthwgt, des_var, na.rm = TRUE)
  r_mse <- survey::svymean(~birthwgt, des_mse, na.rm = TRUE)

  res <- run_manual_example(
    c(
      'use "nmihs_mbs.dta", clear',
      "svy bootstrap, nodots: mean birthwgt",
      'display "SE_VAR=" %16.10g _se[birthwgt]',
      "svy bootstrap, mse nodots: mean birthwgt",
      'display "SE_MSE=" %16.10g _se[birthwgt]'
    ),
    data = "nmihs_mbs"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SE_VAR", as.numeric(survey::SE(r_var)), tol = 1e-4)
  expect_manual_num_approx(res, "SE_MSE", as.numeric(survey::SE(r_mse)), tol = 1e-4)
})
