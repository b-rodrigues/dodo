# Stata 19 Survey Data Reference Manual — svy bootstrap
# https://www.stata.com/manuals/svysvybootstrap.pdf
#
# Examples 1-2: Bootstrap variance estimation on nmihs_bs (1000 reps) and mean
# bootstrap on nmihs_mbs (200 reps, bsn=5), custom exp_list, plus R oracles.

test_that("svybootstrap manual 013: examples 1-2 on nmihs_bs and nmihs_mbs", {
  res <- run_manual_example(
    c(
      'display "EX1_SVY"',
      'use "nmihs_bs.dta", clear',
      "svyset",
      'display "EX1_MEAN"',
      "svy, nodots: mean birthwgt",
      'display "EX1_N=" e(N)',
      'display "EX1_POP=" %16.2f e(N_pop)',
      'display "EX1_REPS=" e(N_reps)',
      'display "EX1_VCE=" e(vce)',
      'display "EX2_SVY"',
      'use "nmihs_mbs.dta", clear',
      "svyset",
      'display "EX2_MEAN"',
      "svy, nodots: mean birthwgt",
      'display "EX2_REPS=" e(N_reps)',
      'display "EX2_BSN=" e(bsn)',
      'display "EX2_EXP"',
      "svy bootstrap diff=(_b[birthwgt]-3350), nodots: mean birthwgt",
      'display "EX2_DIFF_B=" %16.10g _b[diff]',
      'display "EX2_DIFF_SE=" %16.10g _se[diff]'
    ),
    data = c("nmihs_bs", "nmihs_mbs")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1s <- manual_section(res, "EX1_SVY", "EX1_MEAN")
  expect_manual_output_match(e1s, "VCE:\\s+bootstrap")
  expect_manual_output_match(e1s, "bsrw1")

  e1m <- manual_section(res, "EX1_MEAN", "EX2_SVY")
  expect_manual_num_approx(e1m, "EX1_N", 9946, tol = 0)
  expect_manual_num_approx(e1m, "EX1_POP", 3895562, tol = 5)
  expect_manual_num_approx(e1m, "EX1_REPS", 1000, tol = 0)
  expect_manual_row_approx(e1m, "^\\s*birthwgt\\s+", c(3355.452, 6.520637, 3342.672, 3368.233), tol = 1e-2)

  e2s <- manual_section(res, "EX2_SVY", "EX2_MEAN")
  expect_manual_output_match(e2s, "Bootstrap samples:\\s+5")

  e2m <- manual_section(res, "EX2_MEAN", "EX2_EXP")
  expect_manual_num_approx(e2m, "EX2_REPS", 200, tol = 0)
  expect_manual_num_approx(e2m, "EX2_BSN", 5, tol = 0)
  expect_manual_row_approx(e2m, "^\\s*birthwgt\\s+", c(3355.452, 5.712574, 3344.256, 3366.649), tol = 1e-2)

  expect_manual_num_approx(res, "EX2_DIFF_B", 5.452, tol = 1e-2)
  expect_manual_num_approx(res, "EX2_DIFF_SE", 5.712574, tol = 1e-3)
})

test_that("svybootstrap manual 013: R svrepdesign oracle on nmihs_bs and nmihs_mbs", {
  dmbs <- load_svy_dta("nmihs_mbs")
  mbs_cols <- grep("^mbsrw", names(dmbs), value = TRUE)
  desmbs <- survey::svrepdesign(
    weights = ~finwgt, repweights = dmbs[, mbs_cols],
    type = "bootstrap", scale = 5 / length(mbs_cols), rscales = rep(1, length(mbs_cols)),
    data = dmbs, mse = FALSE, combined.weights = TRUE
  )
  rm <- survey::svymean(~birthwgt, desmbs, na.rm = TRUE)

  res <- run_manual_example(
    c(
      'use "nmihs_mbs.dta", clear',
      "svy, nodots: mean birthwgt",
      'display "R_B=" %16.10g _b[birthwgt]',
      'display "R_SE=" %16.10g _se[birthwgt]'
    ),
    data = "nmihs_mbs"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", as.numeric(coef(rm)), tol = 1e-4)
  expect_manual_num_approx(res, "R_SE", as.numeric(survey::SE(rm)), tol = 1e-4)
})
