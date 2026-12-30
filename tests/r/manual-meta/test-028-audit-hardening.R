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
  sg_sec <- manual_section(res, "SG_MISS_START", "SG_MISS_END")
  expect_false(any(grepl("Group:\\s*$", sg_sec$lines, perl = TRUE)))
  expect_manual_output_match(sg_sec, "Number of studies\\s+=\\s+12")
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

test_that("third-pass audit hardening: filtered pools, df_r, abbreviations, custom estat sd, plots, psycorr NaN, zerocells", {
  res <- run_manual_example(
    c(
      # 1. Pre-filtered subgroup/cumulative pools & all-missing -> r(2000)
      'use "bcgset.dta", clear',
      "replace alloc = . in 1",
      "meta summarize, subgroup(alloc)",
      'display "SG_N=" r(N)',
      "replace latitude = . in 2",
      "meta summarize, cumulative(latitude)",
      'display "CUM_N=" r(N)',
      "replace alloc = .",
      "capture noisily meta summarize, subgroup(alloc)",
      'display "SG_ALLMISS_RC=" _rc',
      "capture noisily meta funnelplot, by(alloc)",
      'display "FN_ALLMISS_RC=" _rc',
      "replace latitude = .",
      "capture noisily meta summarize, cumulative(latitude)",
      'display "CUM_ALLMISS_RC=" _rc',
      # 2. Normal-z meta regress omits e(df_r); tdistribution sets e(df_r); replay header & nometashow
      'use "bcgset.dta", clear',
      "meta regress latitude_c",
      'display "Z_DFR=" e(df_r)',
      'display "REG_REPLAY_START"',
      "meta regress, eform",
      'display "REG_REPLAY_END"',
      'display "REG_NMS_START"',
      "meta regress, nometashow",
      'display "REG_NMS_END"',
      "meta regress latitude_c, tdistribution",
      'display "T_DFR=" e(df_r)',
      # 3. predict ..., fixedonly residuals se(...) stays finite/non-negative
      "meta regress latitude_c",
      "predict double r_fo, fixedonly residuals se(se_fo)",
      'display "FO_SE1=" se_fo[1]',
      # 4. Intermediate abbreviations & CLI validation
      "capture noisily meta summarize, dla",
      'display "ABBR_DLA_RC=" _rc',
      "capture noisily meta summarize, random(dla) cform(%9.3f)",
      'display "ABBR_RDLA_RC=" _rc',
      "meta regress latitude_c",
      "capture noisily estat bubbl",
      'display "ABBR_BUBBL_RC=" _rc',
      "capture noisily predict double u_ab, reff",
      'display "ABBR_REFF_RC=" _rc',
      "capture noisily predict double u_bad, bogus",
      'display "PRED_BOGUS_RC=" _rc',
      "capture noisily meta clear extra",
      'display "CLR_EXTRA_RC=" _rc',
      "capture noisily meta query, bogus",
      'display "QRY_BOGUS_RC=" _rc',
      "capture noisily meta trimfill, itermethod(mhaenszel)",
      'display "TF_MH_RC=" _rc',
      'use "schoolcal.dta", clear',
      "meta meregress stdmdiff || district:, essevar(se)",
      'display "ME_ABBR_N=" e(N)',
      "capture noisily estat heterogeneity, bogus",
      'display "HET_BOGUS_RC=" _rc',
      "meta multilevel stdmdiff, relevel(district) essevar(se)",
      'display "ML_ABBR_N=" e(N)',
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2, wcovvar(v*)",
      'display "MV_ABBR_N=" e(N_studies)',
      # 5. estat sd, post deduplicates shared custom params & clears last_meta_me
      'use "schoolcal.dta", clear',
      "matrix B = (.a, .5 \\ .5, .a)",
      "meta meregress stdmdiff year_c || district: year_c, covariance(custom B) essevariable(se)",
      'display "CUST_SD_START"',
      "estat sd, post",
      'display "CUST_SD_END"',
      "matrix BC = e(b)",
      "matrix VC = e(V)",
      'display "CUST_BCOL=" colsof(BC)',
      'display "CUST_VROW=" rowsof(VC)',
      "capture noisily meta meregress",
      'display "AFTER_POST_ME_RC=" _rc',
      # 6. Single plot() in forestplot, credinterval bounds, and one-signed funnel contour apex
      'use "bcgset.dta", clear',
      "meta forestplot, credinterval",
      'graph export "fp_cred.svg", replace',
      "meta forestplot, plot(_meta_es _meta_cil _meta_ciu)",
      'graph export "fp_single_plot.svg", replace',
      "gen double pos_es = abs(_meta_es) + 0.5",
      "meta set pos_es _meta_se",
      "meta funnelplot, contours(1 5 10)",
      'graph export "fn_onesign.svg", replace',
      # 7. meta psycorr missing idvar skipped & BVIRR mixed-indicator requires nu()
      'use "mapsycorr_uvirr.dta", clear',
      "gen byte my_idx_r = _n <= 6",
      "replace my_idx_r = . in 1",
      "meta psycorr rho n, xreliability(rxxr, restricted(my_idx_r))",
      'display "PSY_IDMISS_ES1=" _meta_es[1]',
      'display "PSY_IDMISS_K=" r(K)',
      "capture noisily meta psycorr rho n, xreliability(rxxr, restricted(my_idx_r)) xuratios(ux) yuratios(ux)",
      'display "PSY_BVIRR_NONU_RC=" _rc',
      # 8. meta update, esize(...) preserves prior zerocells(0.5, allif0)
      'use "bcg.dta", clear',
      "replace npost = 0 in 1",
      "meta esize npost nnegt nposc nnegc, esize(lnoratio) zerocells(0.5, allif0)",
      "meta update, esize(lnrratio)",
      'display "UPD_ZC_ES2=" _meta_es[2]',
      'use "bcg.dta", clear',
      "replace npost = 0 in 1",
      "meta esize npost nnegt nposc nnegc, esize(lnrratio) zerocells(0.5, allif0)",
      'display "REF_ZC_ES2=" _meta_es[2]'
    ),
    data = c("bcgset", "schoolcal", "periodontal", "mapsycorr_uvirr", "bcg")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SG_N", 12, tol = 1e-12)
  expect_manual_num_approx(res, "CUM_N", 12, tol = 1e-12)
  expect_manual_num_approx(res, "SG_ALLMISS_RC", 2000, tol = 1e-12)
  expect_manual_num_approx(res, "FN_ALLMISS_RC", 2000, tol = 1e-12)
  expect_manual_num_approx(res, "CUM_ALLMISS_RC", 2000, tol = 1e-12)
  expect_true(!is.finite(manual_num(res, "Z_DFR")))
  expect_manual_num_approx(res, "T_DFR", 11, tol = 1e-12)
  rep_sec <- manual_section(res, "REG_REPLAY_START", "REG_REPLAY_END")
  expect_manual_output_match(rep_sec, "Number of obs")
  expect_manual_output_match(rep_sec, "tau2")
  expect_manual_output_match(rep_sec, "exp\\(b\\)")
  nms_sec <- manual_section(res, "REG_NMS_START", "REG_NMS_END")
  expect_false(any(grepl("Effect-size label:", nms_sec$lines, fixed = TRUE)))
  expect_true(is.finite(manual_num(res, "FO_SE1")) && manual_num(res, "FO_SE1") >= 0)
  expect_manual_num_approx(res, "ABBR_DLA_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_RDLA_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_BUBBL_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "ABBR_REFF_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "PRED_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "CLR_EXTRA_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "QRY_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "TF_MH_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ME_ABBR_N", 56, tol = 1e-12)
  expect_manual_num_approx(res, "HET_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ML_ABBR_N", 56, tol = 1e-12)
  expect_manual_num_approx(res, "MV_ABBR_N", 5, tol = 1e-12)
  cust_sec <- manual_section(res, "CUST_SD_START", "CUST_SD_END")
  expect_equal(sum(grepl("sd\\(year_c _cons\\)", cust_sec$lines)), 1L)
  expect_manual_num_approx(res, "CUST_BCOL", 2, tol = 1e-12)
  expect_manual_num_approx(res, "CUST_VROW", 2, tol = 1e-12)
  expect_manual_num_approx(res, "AFTER_POST_ME_RC", 301, tol = 1e-12)
  svg_cred <- paste(readLines(file.path(res$workdir, "fp_cred.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl('class="forest-cred-interval"', svg_cred, fixed = TRUE))
  expect_manual_plot_saved(res, "fp_single_plot.svg")
  svg_fn <- paste(readLines(file.path(res$workdir, "fn_onesign.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("0\\.00", svg_fn))
  expect_true(!is.finite(manual_num(res, "PSY_IDMISS_ES1")))
  expect_manual_num_approx(res, "PSY_BVIRR_NONU_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "UPD_ZC_ES2", manual_num(res, "REF_ZC_ES2"), tol = 1e-10)
})

test_that("fourth-pass audit hardening: bare meta update flags, se() parsing, regress guards, strict validation", {
  res <- run_manual_example(
    c(
      # 1. Bare meta update flags: fisherz & holkinse
      'use "adherence.dta", clear',
      "meta esize rho n, correlation",
      "meta update, fisherz",
      'display "UPD_FZ_ES1=" _meta_es[1]',
      'display "UPD_FZ_REF1=" atanh(rho[1])',
      'use "metaescnt.dta", clear',
      "meta esize n1 m1 sd1 n2 m2 sd2",
      'display "CNT_SE_DEF=" _meta_se[1]',
      "meta update, holkinse",
      'display "CNT_SE_HOLK=" _meta_se[1]',
      # 2. mvregress se(jriley, truncated) matches se(truncjriley); invalid se() -> r(198)
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(reml, se(jriley, truncated))",
      'display "JR_TWOTOK_SE=" _se[y1:pubyear]',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(reml, se(truncjriley))",
      'display "JR_ONE_SE=" _se[y1:pubyear]',
      "capture noisily meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(reml, se(bogus))",
      'display "MV_SE_BOGUS_RC=" _rc',
      "capture noisily meta mvregress, bogusopt",
      'display "MV_REP_BOGUS_RC=" _rc',
      "capture noisily meta mvregress y1 y2 = pubyear, wcovvariables(v*) bogusopt",
      'display "MV_FIT_BOGUS_RC=" _rc',
      # 3. predict strict equation() validation
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*)",
      "capture noisily predict double f_bad, xb equation(bad_eq)",
      'display "PRED_EQ_BAD_RC=" _rc',
      "capture noisily predict double f_oob, xb equation(#99)",
      'display "PRED_EQ_OOB_RC=" _rc',
      # 4. meta summarize se(bogus), sort(no_such_var), meta regress guards
      'use "bcgset.dta", clear',
      "capture noisily meta summarize, se(bogus)",
      'display "SUM_SE_BOGUS_RC=" _rc',
      "capture noisily meta summarize, sort(no_such_var)",
      'display "SUM_SORT_BAD_RC=" _rc',
      "capture noisily meta forestplot, sort(no_such_var)",
      'display "FP_SORT_BAD_RC=" _rc',
      "capture noisily meta regress latitude_c, common",
      'display "REG_COM_MOD_RC=" _rc',
      "capture noisily meta regress latitude_c, fixed(mhaenszel)",
      'display "REG_MH_RC=" _rc',
      # 5. meta set / meta update studysize validation
      "capture noisily meta set _meta_es _meta_se, studysize(no_such_var)",
      'display "SET_SS_BAD_RC=" _rc',
      "capture noisily meta update, studysize(no_such_var)",
      'display "UPD_SS_BAD_RC=" _rc',
      # 6. meta meregress / meta multilevel unknown options & predict strict relevel()
      'use "schoolcal.dta", clear',
      "capture noisily meta meregress stdmdiff || district:, essevariable(se) bogusopt",
      'display "ME_FIT_BOGUS_RC=" _rc',
      "meta meregress stdmdiff || district:, essevariable(se)",
      "capture noisily meta meregress, bogusopt",
      'display "ME_REP_BOGUS_RC=" _rc',
      "capture noisily predict double u_badlvl, reffects relevel(bad_level)",
      'display "PRED_RL_BAD_RC=" _rc',
      "capture noisily meta multilevel stdmdiff, relevels(district) essevariable(se) bogusopt",
      'display "ML_FIT_BOGUS_RC=" _rc',
      # 7. meta psycorr impute(perf) valid abbreviation; impute(bogus) -> r(198)
      'use "mapsycorr_uvirr.dta", clear',
      "capture noisily meta psycorr rho n, xreliability(rxxr) impute(perf)",
      'display "PSY_IMP_PERF_RC=" _rc',
      "capture noisily meta psycorr rho n, xreliability(rxxr) impute(bogus)",
      'display "PSY_IMP_BOGUS_RC=" _rc'
    ),
    data = c("adherence", "metaescnt", "periodontal", "bcgset", "schoolcal", "mapsycorr_uvirr")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "UPD_FZ_ES1", manual_num(res, "UPD_FZ_REF1"), tol = 1e-10)
  expect_true(is.finite(manual_num(res, "CNT_SE_DEF")) && is.finite(manual_num(res, "CNT_SE_HOLK")))
  expect_true(abs(manual_num(res, "CNT_SE_HOLK") - manual_num(res, "CNT_SE_DEF")) > 1e-6)
  expect_manual_num_approx(res, "JR_TWOTOK_SE", manual_num(res, "JR_ONE_SE"), tol = 1e-10)
  expect_manual_num_approx(res, "MV_SE_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "MV_REP_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "MV_FIT_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "PRED_EQ_BAD_RC", 111, tol = 1e-12)
  expect_manual_num_approx(res, "PRED_EQ_OOB_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "SUM_SE_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "SUM_SORT_BAD_RC", 111, tol = 1e-12)
  expect_manual_num_approx(res, "FP_SORT_BAD_RC", 111, tol = 1e-12)
  expect_manual_num_approx(res, "REG_COM_MOD_RC", 498, tol = 1e-12)
  expect_manual_num_approx(res, "REG_MH_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "SET_SS_BAD_RC", 111, tol = 1e-12)
  expect_manual_num_approx(res, "UPD_SS_BAD_RC", 111, tol = 1e-12)
  expect_manual_num_approx(res, "ME_FIT_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ME_REP_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "PRED_RL_BAD_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "ML_FIT_BOGUS_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "PSY_IMP_PERF_RC", 0, tol = 1e-12)
  expect_manual_num_approx(res, "PSY_IMP_BOGUS_RC", 198, tol = 1e-12)
})

test_that("fifth-pass review nits: inherited mhaenszel/peto fallback in meta regress and esize suboption reset", {
  res <- run_manual_example(
    c(
      # 1. Inherited common(mhaenszel) in meta regress _cons vs explicit override & moderator error
      'use "bcg.dta", clear',
      "meta esize npost nnegt nposc nnegc, common(mhaenszel)",
      'display "SEC_MH_CONS"',
      "capture noisily meta regress _cons",
      'display "MH_CONS_RC=" _rc',
      'display "MH_CONS_METHOD=" e(method)',
      'display "MH_CONS_B=" _b[_cons]',
      'display "SEC_MH_END"',
      "meta summarize, common(invvariance)",
      'display "IV_THETA=" r(theta)',
      "capture noisily meta regress _cons, common(mhaenszel)",
      'display "EXP_COM_MH_RC=" _rc',
      "capture noisily meta regress _cons, fixed(mhaenszel)",
      'display "EXP_FIX_MH_RC=" _rc',
      'display "SEC_MH_MOD"',
      "capture noisily meta regress latitude",
      'display "MH_MOD_RC=" _rc',
      'display "SEC_MH_MOD_END"',
      # 2. Inherited common(peto) in meta regress _cons vs explicit override
      "meta esize npost nnegt nposc nnegc, esize(lnorpeto) common(peto)",
      'display "SEC_PETO_CONS"',
      "capture noisily meta regress _cons",
      'display "PETO_CONS_RC=" _rc',
      'display "PETO_CONS_METHOD=" e(method)',
      'display "SEC_PETO_END"',
      "capture noisily meta regress _cons, common(peto)",
      'display "EXP_COM_PETO_RC=" _rc',
      # 3. Stale esize() suboption flags reset across meta update, esize(...)
      'use "metaescnt.dta", clear',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(hedgesg, exact holkinse)",
      "meta update, esize(mdiff)",
      'display "SEC_Q_MDIFF"',
      "meta query",
      'display "SEC_Q_MDIFF_END"',
      'display `"HOLK=|`: char _dta[_meta_esopt_holkinse]\'|"\'',
      'display `"EXACT=|`: char _dta[_meta_esopt_exact]\'|"\'',
      "meta update, esize(mdiff, unequal)",
      'display "SEC_Q_UNEQUAL"',
      "meta query",
      'display "SEC_Q_UNEQUAL_END"',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(hedgesg, holkinse)",
      "meta update, esize(cohend)",
      'display "COHEND_UPD_SE1=" _meta_se[1]',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(cohend)",
      'display "COHEND_FRESH_SE1=" _meta_se[1]'
    ),
    data = c("bcg", "metaescnt")
  )

  expect_identical(res$status, 0L, info = res$output)

  mh_sec <- manual_section(res, "SEC_MH_CONS", "SEC_MH_END")
  expect_manual_num_approx(res, "MH_CONS_RC", 0, tol = 1e-12)
  expect_manual_output_match(mh_sec, "note: method mhaenszel is not allowed with meta regress; using invvariance method")
  expect_identical(manual_tag(res, "MH_CONS_METHOD"), "invvariance")
  expect_manual_num_approx(res, "MH_CONS_B", manual_num(res, "IV_THETA"), tol = 1e-10)
  expect_manual_num_approx(res, "EXP_COM_MH_RC", 198, tol = 1e-12)
  expect_manual_num_approx(res, "EXP_FIX_MH_RC", 198, tol = 1e-12)

  mh_mod_sec <- manual_section(res, "SEC_MH_MOD", "SEC_MH_MOD_END")
  expect_manual_num_approx(res, "MH_MOD_RC", 498, tol = 1e-12)
  expect_false(any(grepl("note: method mhaenszel", mh_mod_sec$lines, fixed = TRUE)), info = mh_mod_sec$output)

  peto_sec <- manual_section(res, "SEC_PETO_CONS", "SEC_PETO_END")
  expect_manual_num_approx(res, "PETO_CONS_RC", 0, tol = 1e-12)
  expect_manual_output_match(peto_sec, "note: method peto is not allowed with meta regress; using invvariance method")
  expect_identical(manual_tag(res, "PETO_CONS_METHOD"), "invvariance")
  expect_manual_num_approx(res, "EXP_COM_PETO_RC", 198, tol = 1e-12)

  q_mdiff <- manual_section(res, "SEC_Q_MDIFF", "SEC_Q_MDIFF_END")
  expect_manual_output_match(q_mdiff, "Std\\. err\\. adj\\.:\\s+None")
  expect_false(any(grepl("Hedges-Olkin", q_mdiff$lines, fixed = TRUE)), info = q_mdiff$output)
  expect_identical(manual_tag(res, "HOLK"), "||")
  expect_identical(manual_tag(res, "EXACT"), "||")

  q_unequal <- manual_section(res, "SEC_Q_UNEQUAL", "SEC_Q_UNEQUAL_END")
  expect_manual_output_match(q_unequal, "Std\\. err\\. adj\\.:\\s+Unequal")

  expect_manual_num_approx(res, "COHEND_UPD_SE1", manual_num(res, "COHEND_FRESH_SE1"), tol = 1e-12)
})

test_that("sixth-pass review fixes: stale meta state isolation, mvregress reffects depvar/equation, inherited icma in bias/trimfill", {
  res <- run_manual_example(
    c(
      # 1. Stale last_meta_* isolation after non-meta e-class command & estimates store/restore
      'use "schoolcal.dta", clear',
      "meta meregress stdmdiff || district:, essevariable(se)",
      "regress stdmdiff year",
      "capture noisily estat heterogeneity",
      'display "NONMETA_HET_RC=" _rc',
      "capture noisily estat recovariance",
      'display "NONMETA_RECOV_RC=" _rc',
      "estimates store nonmeta_reg",
      "estimates restore nonmeta_reg",
      "capture noisily estat heterogeneity",
      'display "RESTORED_HET_RC=" _rc',
      "capture noisily estat recovariance",
      'display "RESTORED_RECOV_RC=" _rc',
      # 2. meta mvregress predict ..., reffects / reses respects depvar(#2) / equation(y2)
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*)",
      "predict double u_all*, reffects reses(se_all*, diagnostic)",
      "predict double u2_dv, reffects depvar(#2)",
      "predict double u2_eq, reffects equation(y2) reses(se2_eq, diagnostic)",
      "predict double se2_only, reses(, diagnostic) depvar(#2)",
      'display "MV_U1=" u_all1[1]',
      'display "MV_U2=" u_all2[1]',
      'display "MV_U2_DV=" u2_dv[1]',
      'display "MV_U2_EQ=" u2_eq[1]',
      'display "MV_SE1=" se_all1[1]',
      'display "MV_SE2=" se_all2[1]',
      'display "MV_SE2_EQ=" se2_eq[1]',
      'display "MV_SE2_ONLY=" se2_only[1]',
      # 3. Inherited icma in meta bias and meta trimfill
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n, xreliability(rxxr)",
      'display "SEC_BIAS_INH"',
      "meta bias, egger",
      'display "BIAS_INH_B1=" r(beta1)',
      'display "BIAS_INH_SE=" r(se)',
      'display "SEC_BIAS_INH_END"',
      "meta bias, egger random(reml)",
      'display "BIAS_REML_B1=" r(beta1)',
      'display "BIAS_REML_SE=" r(se)',
      "capture noisily meta bias, egger random(icma)",
      'display "BIAS_ICMA_RC=" _rc',
      'display "SEC_TF_INH"',
      "meta trimfill",
      "matrix TF_INH = r(table)",
      'display "TF_INH_OBS=" TF_INH[1,1]',
      'display "TF_INH_FULL=" TF_INH[2,1]',
      'display "SEC_TF_INH_END"',
      "meta trimfill, random(reml)",
      "matrix TF_REML = r(table)",
      'display "TF_REML_OBS=" TF_REML[1,1]',
      'display "TF_REML_FULL=" TF_REML[2,1]',
      "capture noisily meta trimfill, random(icma)",
      'display "TF_ICMA_RC=" _rc'
    ),
    data = c("schoolcal", "periodontal", "mapsycorr_uvirr")
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "NONMETA_HET_RC", 321, tol = 1e-12)
  expect_manual_num_approx(res, "NONMETA_RECOV_RC", 321, tol = 1e-12)
  expect_manual_num_approx(res, "RESTORED_HET_RC", 321, tol = 1e-12)
  expect_manual_num_approx(res, "RESTORED_RECOV_RC", 321, tol = 1e-12)

  expect_true(abs(manual_num(res, "MV_U2") - manual_num(res, "MV_U1")) > 1e-6)
  expect_manual_num_approx(res, "MV_U2_DV", manual_num(res, "MV_U2"), tol = 1e-12)
  expect_manual_num_approx(res, "MV_U2_EQ", manual_num(res, "MV_U2"), tol = 1e-12)
  expect_true(abs(manual_num(res, "MV_SE2") - manual_num(res, "MV_SE1")) > 1e-6)
  expect_manual_num_approx(res, "MV_SE2_EQ", manual_num(res, "MV_SE2"), tol = 1e-12)
  expect_manual_num_approx(res, "MV_SE2_ONLY", manual_num(res, "MV_SE2"), tol = 1e-12)

  bias_sec <- manual_section(res, "SEC_BIAS_INH", "SEC_BIAS_INH_END")
  expect_manual_output_match(bias_sec, "note: method icma is not allowed with meta bias; using reml method")
  expect_manual_output_match(bias_sec, "Method: REML")
  expect_manual_num_approx(res, "BIAS_INH_B1", manual_num(res, "BIAS_REML_B1"), tol = 1e-12)
  expect_manual_num_approx(res, "BIAS_INH_SE", manual_num(res, "BIAS_REML_SE"), tol = 1e-12)
  expect_manual_num_approx(res, "BIAS_ICMA_RC", 198, tol = 1e-12)

  tf_sec <- manual_section(res, "SEC_TF_INH", "SEC_TF_INH_END")
  expect_manual_output_match(tf_sec, "note: method icma is not allowed with meta trimfill; using reml method")
  expect_manual_num_approx(res, "TF_INH_OBS", manual_num(res, "TF_REML_OBS"), tol = 1e-12)
  expect_manual_num_approx(res, "TF_INH_FULL", manual_num(res, "TF_REML_FULL"), tol = 1e-12)
  expect_manual_num_approx(res, "TF_ICMA_RC", 198, tol = 1e-12)
})
