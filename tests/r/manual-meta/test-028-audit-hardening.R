# Audit hardening & edge-case tests for Stata 19 [META] suite
#
# Covers: listwise deletion (missing moderators & group IDs), wcorrelations()
# validation, meta meregress two-comma & RE noconstant routing, double-zero
# binary studies in Harbord/Peters, invalid/conflicting model & unknown options,
# [if]/[in] and r(2000) on declarations, glassdelta/lnpetoor aliases, replay,
# estat recovariance rl(), estat sd post consistency, estimates save/use
# round-trip, and 3-outcome unstructured meta mvregress.

test_that("listwise deletion for missing moderators and group IDs matches metafor", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "replace latitude_c = . in 1/2",
      'display "REG_MISS"',
      "meta regress latitude_c",
      'display "REG_N=" e(N)',
      'display "BIAS_MISS"',
      "meta bias latitude_c, egger",
      'display "BIAS_N=" r(N)',
      'use "schoolcal.dta", clear',
      "replace district = . in 1/3",
      'display "ME_MISS"',
      "meta meregress stdmdiff || district: || school:, essevariable(se)",
      'display "ME_N=" e(N)',
      'display "ML_MISS"',
      "meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'display "ML_N=" e(N)'
    ),
    data = c("bcgset", "schoolcal")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "REG_N", 11, tol = 1e-12)
  expect_manual_num_approx(res, "BIAS_N", 11, tol = 1e-12)
  expect_manual_num_approx(res, "ME_N", 53, tol = 1e-12)
  expect_manual_num_approx(res, "ML_N", 53, tol = 1e-12)

  # Cross-check listwise-deleted meta regress against metafor::rma
  if (requireNamespace("metafor", quietly = TRUE)) {
    bcg <- haven::read_dta(manual_data_path("bcgset"))
    bcg$latitude_c[1:2] <- NA
    fit <- suppressWarnings(
      metafor::rma(yi = bcg$`_meta_es`, sei = bcg$`_meta_se`, mods = ~ latitude_c,
                   data = bcg, method = "REML")
    )
    expect_equal(as.numeric(fit$k), 11)
    rm_sec <- manual_section(res, "REG_MISS", "BIAS_MISS")
    expect_manual_row_approx(
      rm_sec, "^\\s*latitude_c\\s+",
      c(as.numeric(fit$b[2]), as.numeric(fit$se[2])),
      tol = 1e-3
    )
  }
})

test_that("wcorrelations validation rejects invalid/non-PD/wrong-dim and accepts vector", {
  res <- run_manual_example(
    c(
      'use "periodontal.dta", clear',
      "capture noisily meta mvregress y1 y2, wsevariables(s1 s2) wcorrelations(nonexistent_mat)",
      'display "RC_BADNAME=" _rc',
      "matrix bad = (1, 0, 0 \\ 0, 1, 0 \\ 0, 0, 1)",
      "capture noisily meta mvregress y1 y2, wsevariables(s1 s2) wcorrelations(bad)",
      'display "RC_BADDIM=" _rc',
      "matrix nonpd = (1, 0.9, 0.9 \\ 0.9, 1, -0.9 \\ 0.9, -0.9, 1)",
      "use \"smokecess.dta\", clear",
      "gen double s1 = 0.2",
      "gen double s2 = 0.2",
      "gen double s3 = 0.2",
      "capture noisily meta mvregress y*, wsevariables(s1 s2 s3) wcorrelations(nonpd)",
      'display "RC_NONPD=" _rc',
      'use "periodontal.dta", clear',
      "matrix rvec = (0.3)",
      "capture noisily meta mvregress y1 y2, wsevariables(s1 s2) wcorrelations(rvec)",
      'display "RC_VEC=" _rc',
      'display "VEC_N=" e(N_studies)'
    ),
    data = c("periodontal", "smokecess")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "RC_BADNAME", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_BADDIM", 503, tol = 1e-12)
  expect_true(manual_num(res, "RC_NONPD") %in% c(198, 506))
  expect_manual_num_approx(res, "RC_VEC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "VEC_N", 5, tol = 1e-12)
})

test_that("meta meregress two-comma syntax, RE noconstant, and random-slope I2_HT guard", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      'display "TWOCOMMA"',
      "meta meregress stdmdiff year || district: year, covariance(unstructured), essevariable(se)",
      'display "TC_KF=" e(k_f)',
      'display "TC_KR=" e(k_r)',
      'display "RENC"',
      "meta meregress stdmdiff year || district: year, noconstant essevariable(se)",
      'display "RENC_KF=" e(k_f)',
      'display "RENC_KR=" e(k_r)',
      'display "HET_SLOPE"',
      "estat heterogeneity",
      'display "RL_OK"',
      "estat recovariance, rl(district)",
      "capture noisily estat recovariance, rl(no_such_level)",
      'display "RC_BADRL=" _rc'
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)
  # Two-comma covariance(unstructured) yields 3 RE params (2 SD + 1 corr)
  expect_manual_num_approx(res, "TC_KF", 2, tol = 1e-12)
  expect_manual_num_approx(res, "TC_KR", 3, tol = 1e-12)
  # RE noconstant must NOT drop the fixed-effects constant (k_f = 2, k_r = 1)
  expect_manual_num_approx(res, "RENC_KF", 2, tol = 1e-12)
  expect_manual_num_approx(res, "RENC_KR", 1, tol = 1e-12)
  hs <- manual_section(res, "HET_SLOPE", "RL_OK")
  expect_manual_output_match(hs, "random-intercepts models")
  expect_manual_num_approx(res, "RC_BADRL", 198, tol = 1e-12)
})

test_that("double-zero binary studies handled in Harbord & Peters, aliases, options, [if]/[in], r(2000)", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "replace npost = 0 in 1",
      "replace nposc = 0 in 1",
      "meta esize npost nnegt nposc nnegc, esize(lnpetoor)",
      'display "RC_PETO=" _rc',
      "meta bias, harbord",
      'display "HARB_N=" r(N)',
      "meta bias, peters",
      'display "PET_N=" r(N)',
      "capture noisily meta summarize, common(reml)",
      'display "RC_CM_REML=" _rc',
      "capture noisily meta summarize, random(mhaenszel)",
      'display "RC_RE_MH=" _rc',
      "capture noisily meta summarize, bogusopt123",
      'display "RC_BOGUS=" _rc',
      "gen double my_es = _meta_es",
      "gen double my_se = _meta_se",
      "capture noisily meta set my_es my_se if latitude > 999",
      'display "RC_EMPTY=" _rc',
      "meta set my_es my_se if latitude < 30",
      "meta query",
      'display "IF_K=" r(K)',
      'display "USER_ES2=" my_es[2]',
      'use "pupiliqset.dta", clear',
      "gen double n1 = 30",
      "gen double m1 = 10 + stdmdiff",
      "gen double sd1 = 2",
      "gen double n2 = 30",
      "gen double m2 = 10",
      "gen double sd2 = 2",
      "capture noisily meta esize n1 m1 sd1 n2 m2 sd2, esize(glassdelta)",
      'display "RC_GLASS=" _rc'
    ),
    data = c("bcgset", "pupiliqset")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "RC_PETO", 0, tol = 1e-12)
  expect_manual_num_approx(res, "HARB_N", 12, tol = 1e-12)
  expect_manual_num_approx(res, "PET_N", 12, tol = 1e-12)
  expect_manual_num_approx(res, "RC_CM_REML", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_RE_MH", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_BOGUS", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_EMPTY", 2000, tol = 1e-12)
  expect_true(manual_num(res, "IF_K") < 13 && manual_num(res, "IF_K") > 0)
  expect_true(is.finite(manual_num(res, "USER_ES2")))
  expect_manual_num_approx(res, "RC_GLASS", 0, tol = 1e-12)
})

test_that("replay, estat sd post consistency, estimates save/use, and 3-outcome unstructured mvregress", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta regress latitude_c",
      'display "REG_REPLAY"',
      "meta regress, eform",
      'estimates save "mreg.ster", replace',
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2, wcovvariables(v11 v12 v22)",
      'display "MV_REPLAY"',
      "meta mvregress, variance level(90)",
      "estat sd, post",
      "matrix B = e(b)",
      "matrix V = e(V)",
      'display "MV_SD_BCOL=" colsof(B)',
      'display "MV_SD_VROW=" rowsof(V)',
      'display "MV_SD_VCOL=" colsof(V)',
      'estimates use "mreg.ster"',
      'display "LOADED_CMD=" e(cmd)',
      'display "LOADED_N=" e(N)',
      'use "schoolcal.dta", clear',
      "meta meregress stdmdiff || district: || school:, essevariable(se)",
      "estat sd, post",
      "matrix BM = e(b)",
      "matrix VM = e(V)",
      'display "ME_SD_BCOL=" colsof(BM)',
      'display "ME_SD_VROW=" rowsof(VM)',
      'display "ME_SD_VCOL=" colsof(VM)',
      'use "smokecess.dta", clear',
      'display "MV3_UNS"',
      "meta mvregress y*, wcovvariables(v*) random(mle, covariance(unstructured))",
      'display "MV3_RC=" _rc',
      'display "MV3_LL=" e(ll)'
    ),
    data = c("bcgset", "periodontal", "schoolcal", "smokecess")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(manual_section(res, "REG_REPLAY", "MV_REPLAY"), "exp\\(b\\)")
  expect_manual_output_match(manual_section(res, "MV_REPLAY", "MV3_UNS"), "90% conf\\. interval")
  expect_manual_num_approx(res, "MV_SD_BCOL", 3, tol = 1e-12)
  expect_manual_num_approx(res, "MV_SD_VROW", 3, tol = 1e-12)
  expect_manual_num_approx(res, "MV_SD_VCOL", 3, tol = 1e-12)
  expect_manual_output_match(res, "LOADED_CMD=meta regress")
  expect_manual_num_approx(res, "LOADED_N", 13, tol = 1e-12)
  expect_manual_num_approx(res, "ME_SD_BCOL", 2, tol = 1e-12)
  expect_manual_num_approx(res, "ME_SD_VROW", 2, tol = 1e-12)
  expect_manual_num_approx(res, "ME_SD_VCOL", 2, tol = 1e-12)
  expect_manual_num_approx(res, "MV3_RC", 0, tol = 1e-12)
  expect_true(is.finite(manual_num(res, "MV3_LL")))
})
