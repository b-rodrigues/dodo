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

test_that("second-pass audit hardening: abbreviations, [if]/[in] isolation, missing groups, replay, and postestimation", {
  res <- run_manual_example(
    c(
      # 1. Abbreviation matching: valid intermediate abbreviations succeed; prefix collisions fail r(198)
      'use "bcgset.dta", clear',
      "meta regress latitude_c, noconst",
      'display "ABBR_NOCONST=" _rc',
      "meta summarize, tdistrib",
      'display "ABBR_TDIST=" _rc',
      "meta summarize, subgro(alloc)",
      'display "ABBR_SUBGRO=" _rc',
      "capture noisily meta summarize, seed(123)",
      'display "RC_SEED=" _rc',
      "capture noisily meta summarize, filter(1)",
      'display "RC_FILTER=" _rc',
      "capture noisily meta summarize, range(1 2)",
      'display "RC_RANGE=" _rc',
      "capture noisily meta set _meta_es _meta_se, studylab(trial)",
      'display "ABBR_SLAB=" _rc',
      # 2. [if]/[in] isolation on meta set (bad excluded row does not trigger r(498))
      "gen double my_es = _meta_es",
      "gen double my_se = _meta_se",
      "replace my_se = -1 in 1",
      "capture noisily meta set my_es my_se in 2/13",
      'display "SET_IF_RC=" _rc',
      "meta query",
      'display "SET_IF_K=" r(K)',
      # r(2000) leaves prior metadata intact
      "capture noisily meta set my_es my_se if latitude > 999",
      'display "EMPTY_KEEP_RC=" _rc',
      "meta query",
      'display "EMPTY_KEEP_K=" r(K)',
      # 3. [if]/[in] isolation on meta esize (zero cell in excluded row does not affect in-sample)
      'use "bcg.dta", clear',
      "replace npost = 0 in 1",
      "meta esize npost nnegt nposc nnegc if _n > 1, zerocells(0.5, allif0)",
      'display "ES_IN2=" _meta_es[2]',
      'use "bcg.dta", clear',
      "meta esize npost nnegt nposc nnegc if _n > 1",
      'display "ES_REF2=" _meta_es[2]',
      # 4. [if]/[in] isolation on meta psycorr + meta update sample mask preservation
      'use "mapsycorr_uvirr.dta", clear',
      "replace rho = 0.99 in 1",
      "meta psycorr rho n if _n > 1",
      'display "PSY_IF_SE2=" _meta_se[2]',
      "meta update, level(90)",
      'display "PSY_UPD_ID1=" _meta_id[1]',
      "meta query",
      'display "PSY_UPD_K=" r(K)',
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n if _n > 1",
      'display "PSY_REF_SE2=" _meta_se[2]',
      # 5. Missing values excluded from subgroup(), cumulative(), and funnelplot, by()
      'use "bcgset.dta", clear',
      "replace alloc = . in 1",
      "replace latitude = . in 2",
      'display "SG_MISS_START"',
      "meta summarize, subgroup(alloc)",
      'display "SG_MISS_END"',
      'display "CUM_MISS_START"',
      "meta summarize, cumulative(latitude)",
      'display "CUM_MISS_END"',
      'meta funnelplot, by(alloc)',
      'graph export "funnel_by_miss.svg", replace',
      # 6. Stale last_meta_* guard + meta multilevel replay
      'use "bcgset.dta", clear',
      "meta regress latitude_c",
      "regress _meta_es latitude_c",
      "capture noisily estat bubbleplot",
      'display "RC_STALE_BUBBLE=" _rc',
      'use "schoolcal.dta", clear',
      "meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'display "ML_REPLAY_START"',
      "meta multilevel, variance",
      'display "ML_REPLAY_END"',
      # 7. meta meregress || district:, noconstant -> r(198) and trailing [if]
      "capture noisily meta meregress stdmdiff || district:, noconstant essevariable(se)",
      'display "RC_EMPTY_RENC=" _rc',
      "meta meregress stdmdiff || district: if _n > 5, essevariable(se)",
      'display "ME_TRAIL_IF_N=" e(N)',
      # 8. meta trimfill invalid estimator -> r(198)
      'use "bcgset.dta", clear',
      "capture noisily meta trimfill, estimator(bogus)",
      'display "RC_TF_BOGUS=" _rc',
      # 9. estat heterogeneity (mv): jwriley(bogus) -> r(111) and subset r() updates
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2, wcovvariables(v11 v12 v22)",
      "capture noisily estat heterogeneity, jwriley(bogus)",
      'display "RC_JWR_BOGUS=" _rc',
      "estat heterogeneity, jwriley(y1)",
      'display "JWR_Y1_I2=" r(I2_JWR)',
      'display "JWR_Y1_R=" r(R_JWR)',
      'display "JWR_Y1_H2=" r(H2_JWR)',
      # 10. .ster round-trip with estat heterogeneity + predict on ME and MV
      'estimates save "mv_rt.ster", replace',
      "clear",
      'use "periodontal.dta", clear',
      'estimates use "mv_rt.ster"',
      "estat heterogeneity",
      'display "MV_RT_I2=" r(I2_Q)',
      "predict double mv_fit*, fitted",
      'display "MV_RT_FIT1=" mv_fit1[1]',
      'display "MV_RT_FIT2=" mv_fit2[1]',
      'use "schoolcal.dta", clear',
      "meta meregress stdmdiff || district: || school:, essevariable(se)",
      'estimates save "me_rt.ster", replace',
      "clear",
      'use "schoolcal.dta", clear',
      'estimates use "me_rt.ster"',
      "estat heterogeneity",
      'display "ME_RT_I2=" r(I2_Q)',
      "predict double me_xb, xb",
      'display "ME_RT_XB1=" me_xb[1]',
      # 11. 3-RE unstructured meta meregress + estat sd, post vs exact delta method
      'use "schoolcal.dta", clear',
      "gen double yr_scaled = (year - 1990) / 10",
      "gen double z_slope = sin(_n)",
      "meta meregress stdmdiff yr_scaled z_slope || district: yr_scaled z_slope, covariance(unstructured), essevariable(se)",
      'display "ME3_KR=" e(k_r)',
      "matrix B_RAW = e(b)",
      "matrix V_RAW = e(V)",
      'display "RAW_V4=" V_RAW[1,1]',
      "forvalues j = 1/6 {",
      "  local col = 3 + `j'",
      '  display "RAW_TH`j\'=" B_RAW[1,`col\']',
      '  display "RAW_VTH`j\'=" V_RAW[`col\',`col\']',
      "}",
      "estat sd, post",
      "matrix B3 = e(b)",
      "matrix V3 = e(V)",
      'display "ME3_SD_BCOL=" colsof(B3)',
      'display "ME3_SD_VROW=" rowsof(V3)',
      "forvalues j = 1/6 {",
      '  display "SD_B`j\'=" B3[1,`j\']',
      '  display "SD_V`j\'=" V3[`j\',`j\']',
      "}"
    ),
    data = c("bcgset", "bcg", "mapsycorr_uvirr", "schoolcal", "periodontal")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "ABBR_NOCONST", 0, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_TDIST", 0, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_SUBGRO", 0, tol = 1e-12)
  expect_manual_num_approx(res, "RC_SEED", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_FILTER", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_RANGE", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_SLAB", 0, tol = 1e-12)
  expect_manual_num_approx(res, "SET_IF_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "SET_IF_K", 12, tol = 1e-12)
  expect_manual_num_approx(res, "EMPTY_KEEP_RC", 2000, tol = 1e-12)
  expect_manual_num_approx(res, "EMPTY_KEEP_K", 12, tol = 1e-12)
  expect_manual_num_approx(res, "ES_IN2", manual_num(res, "ES_REF2"), tol = 1e-10)
  expect_manual_num_approx(res, "PSY_IF_SE2", manual_num(res, "PSY_REF_SE2"), tol = 1e-10)
  expect_true(!is.finite(manual_num(res, "PSY_UPD_ID1")))
  expect_manual_num_approx(res, "PSY_UPD_K", 11, tol = 1e-12)
  expect_false(any(grepl("Group:\\s*$", manual_section(res, "SG_MISS_START", "SG_MISS_END"), perl = TRUE)))
  expect_manual_num_approx(res, "RC_STALE_BUBBLE", 301, tol = 1e-12)
  expect_manual_output_match(manual_section(res, "ML_REPLAY_START", "ML_REPLAY_END"), "var\\(_cons\\)")
  expect_manual_num_approx(res, "RC_EMPTY_RENC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ME_TRAIL_IF_N", 51, tol = 1e-12)
  expect_manual_num_approx(res, "RC_TF_BOGUS", 198, tol = 1e-12)
  expect_manual_num_approx(res, "RC_JWR_BOGUS", 111, tol = 1e-12)
  r_jwr <- manual_num(res, "JWR_Y1_R")
  expect_true(is.finite(manual_num(res, "JWR_Y1_I2")) && is.finite(r_jwr))
  expect_manual_num_approx(res, "JWR_Y1_H2", r_jwr * r_jwr, tol = 1e-10)
  expect_true(is.finite(manual_num(res, "MV_RT_I2")))
  expect_true(is.finite(manual_num(res, "MV_RT_FIT1")) && is.finite(manual_num(res, "MV_RT_FIT2")))
  expect_true(is.finite(manual_num(res, "ME_RT_I2")))
  expect_true(is.finite(manual_num(res, "ME_RT_XB1")))
  expect_manual_num_approx(res, "ME3_KR", 6, tol = 1e-12)
  expect_manual_num_approx(res, "ME3_SD_BCOL", 6, tol = 1e-12)
  expect_manual_num_approx(res, "ME3_SD_VROW", 6, tol = 1e-12)
  for (j in 1:3) {
    sd_j <- exp(manual_num(res, paste0("RAW_TH", j)))
    v_raw <- manual_num(res, paste0("RAW_VTH", j))
    v_got <- manual_num(res, paste0("SD_V", j))
    expect_true(is.finite(v_got) && v_got >= 0)
    expect_manual_num_approx(res, paste0("SD_B", j), sd_j, tol = 1e-6)
    expect_manual_num_approx(res, paste0("SD_V", j), sd_j^2 * v_raw, tol = 1e-4)
  }
  for (k in 4:6) {
    rho_k <- tanh(manual_num(res, paste0("RAW_TH", k)))
    v_raw <- manual_num(res, paste0("RAW_VTH", k))
    v_got <- manual_num(res, paste0("SD_V", k))
    expect_true(is.finite(v_got) && v_got >= 0)
    expect_manual_num_approx(res, paste0("SD_B", k), rho_k, tol = 1e-6)
    expect_manual_num_approx(res, paste0("SD_V", k), (1 - rho_k^2)^2 * v_raw, tol = 1e-4)
  }
})
