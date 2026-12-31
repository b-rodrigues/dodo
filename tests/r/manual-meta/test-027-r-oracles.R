# Independent R Oracle Tests for Stata 19 `[META]` Commands
#
# Each test compares Dodo outputs directly against independent R implementations
# (`metafor`, `meta`, `mixmeta`, `psychmeta`, and base R) AND checks agreement
# with Stata 19 manual results. Known convention differences are accounted for
# explicitly (and documented):
# - Freeman-Tukey proportions: Stata 19 uses 2x `metafor::escalc(measure="PFT")`.
# - `meta mvregress` REML log-likelihood omits Harville's `+0.5*log|X'X|`
#   constant that `mixmeta::logLik()` includes.
# - `meta esize ..., esize(mdiff)` defaults to pooled (homoscedastic) variance
#   (`metafor::escalc(measure="MD", vtype="HO")`).

suppressPackageStartupMessages({
  library(metafor)
  library(meta)
  library(mixmeta)
  library(psychmeta)
})

oracle_dta <- function(name) {
  file.path(manual_meta_data_dir(), paste0(name, ".dta"))
}

test_that("R oracle 1: meta esize continuous, binary, correlation, and proportion vs metafor::escalc", {
  # 1a. Continuous outcomes (metaescnt.dta): Hedges' g & MD (homoscedastic default)
  dc <- haven::read_dta(oracle_dta("metaescnt"))
  es_g <- suppressWarnings(metafor::escalc(measure = "SMD", n1i = n1, m1i = m1, sd1i = sd1, n2i = n2, m2i = m2, sd2i = sd2, data = dc))
  es_md_ho <- metafor::escalc(measure = "MD", n1i = n1, m1i = m1, sd1i = sd1, n2i = n2, m2i = m2, sd2i = sd2, vtype = "HO", data = dc)

  res_cnt <- run_manual_example(
    c(
      'use "metaescnt.dta", clear',
      "meta esize n1 m1 sd1 n2 m2 sd2",
      'display "G1=" _meta_es[1]',
      'display "G1_SE=" _meta_se[1]',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(mdiff)",
      'display "MD1=" _meta_es[1]',
      'display "MD1_SE=" _meta_se[1]',
      'display "MD2=" _meta_es[2]',
      'display "MD2_SE=" _meta_se[2]'
    ),
    data = "metaescnt"
  )
  expect_identical(res_cnt$status, 0L, info = res_cnt$output)
  expect_manual_num_approx(res_cnt, "G1", as.numeric(es_g$yi[1]), tol = 5e-3)
  expect_manual_num_approx(res_cnt, "MD1", as.numeric(es_md_ho$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_cnt, "MD1_SE", sqrt(as.numeric(es_md_ho$vi[1])), tol = 1e-6)
  expect_manual_num_approx(res_cnt, "MD2", as.numeric(es_md_ho$yi[2]), tol = 1e-6)
  expect_manual_num_approx(res_cnt, "MD2_SE", sqrt(as.numeric(es_md_ho$vi[2])), tol = 1e-6)

  # 1b. Binary outcomes (bcg.dta): log RR, log OR, RD
  db <- haven::read_dta(oracle_dta("bcg"))
  es_rr <- metafor::escalc(measure = "RR", ai = npost, bi = nnegt, ci = nposc, di = nnegc, data = db)
  es_or <- metafor::escalc(measure = "OR", ai = npost, bi = nnegt, ci = nposc, di = nnegc, data = db)
  es_rd <- metafor::escalc(measure = "RD", ai = npost, bi = nnegt, ci = nposc, di = nnegc, data = db)

  res_bin <- run_manual_example(
    c(
      'use "bcg.dta", clear',
      "meta esize npost nnegt nposc nnegc, esize(lnrratio)",
      'display "RR1=" _meta_es[1]',
      'display "RR1_SE=" _meta_se[1]',
      "meta esize npost nnegt nposc nnegc, esize(lnoratio)",
      'display "OR1=" _meta_es[1]',
      'display "OR1_SE=" _meta_se[1]',
      "meta esize npost nnegt nposc nnegc, esize(rdiff)",
      'display "RD1=" _meta_es[1]',
      'display "RD1_SE=" _meta_se[1]'
    ),
    data = "bcg"
  )
  expect_identical(res_bin$status, 0L, info = res_bin$output)
  expect_manual_num_approx(res_bin, "RR1", as.numeric(es_rr$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_bin, "RR1_SE", sqrt(as.numeric(es_rr$vi[1])), tol = 1e-6)
  expect_manual_num_approx(res_bin, "OR1", as.numeric(es_or$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_bin, "OR1_SE", sqrt(as.numeric(es_or$vi[1])), tol = 1e-6)
  expect_manual_num_approx(res_bin, "RD1", as.numeric(es_rd$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_bin, "RD1_SE", sqrt(as.numeric(es_rd$vi[1])), tol = 1e-6)

  # 1c. Correlations (adherence.dta): Fisher's z
  da <- haven::read_dta(oracle_dta("adherence"))
  es_z <- metafor::escalc(measure = "ZCOR", ri = rho, ni = n, data = da)
  res_z <- run_manual_example(
    c(
      'use "adherence.dta", clear',
      "meta esize rho n, fisherz",
      'display "Z1=" _meta_es[1]',
      'display "Z1_SE=" _meta_se[1]'
    ),
    data = "adherence"
  )
  expect_identical(res_z$status, 0L, info = res_z$output)
  expect_manual_num_approx(res_z, "Z1", as.numeric(es_z$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_z, "Z1_SE", sqrt(as.numeric(es_z$vi[1])), tol = 1e-6)

  # 1d. Freeman-Tukey proportions (miller1978.dta): Stata = 2 * metafor PFT
  dm <- haven::read_dta(oracle_dta("miller1978"))
  es_pft <- metafor::escalc(measure = "PFT", xi = ndeaths, ni = pensize, data = dm)
  res_p <- run_manual_example(
    c(
      'use "miller1978.dta", clear',
      "meta esize ndeaths pensize",
      'display "P1=" _meta_es[1]',
      'display "P1_SE=" _meta_se[1]'
    ),
    data = "miller1978"
  )
  expect_identical(res_p$status, 0L, info = res_p$output)
  expect_manual_num_approx(res_p, "P1", 2 * as.numeric(es_pft$yi[1]), tol = 1e-6)
  expect_manual_num_approx(res_p, "P1_SE", 2 * sqrt(as.numeric(es_pft$vi[1])), tol = 1e-6)
})

test_that("R oracle 2: meta summarize estimators, MH, Peto, and KH vs metafor::rma and meta::metabin", {
  dp <- haven::read_dta(oracle_dta("pupiliqset"))[1:10, ]
  methods <- c(
    reml = "REML",
    mle = "ML",
    dlaird = "DL",
    ebayes = "PM",
    sjonkman = "SJ",
    hedges = "HE",
    hschmidt = "HS"
  )
  r_fits <- lapply(methods, function(m) metafor::rma(yi = stdmdiff, sei = se, method = m, data = dp))
  r_fe <- metafor::rma(yi = stdmdiff, sei = se, method = "FE", data = dp)
  r_kh <- metafor::rma(yi = stdmdiff, sei = se, method = "REML", test = "knha", data = dp)

  cmds <- c('use "pupiliqset.dta", clear', "keep in 1/10")
  for (nm in names(methods)) {
    cmds <- c(
      cmds,
      sprintf("meta summarize, random(%s)", nm),
      sprintf('display "%s_TH=" r(theta)', toupper(nm)),
      sprintf('display "%s_SE=" r(se)', toupper(nm)),
      sprintf('display "%s_T2=" r(tau2)', toupper(nm))
    )
  }
  cmds <- c(
    cmds,
    "meta summarize, fixed(invvariance)",
    'display "FE_TH=" r(theta)',
    'display "FE_SE=" r(se)',
    'display "FE_Q=" r(Q)',
    "meta summarize, random(reml) se(khartung)",
    'display "KH_SE=" r(se)',
    'display "KH_P=" r(p)'
  )
  res <- run_manual_example(cmds, data = "pupiliqset")
  expect_identical(res$status, 0L, info = res$output)

  for (nm in names(methods)) {
    fit <- r_fits[[nm]]
    expect_manual_num_approx(res, paste0(toupper(nm), "_TH"), as.numeric(fit$beta), tol = 1e-4)
    expect_manual_num_approx(res, paste0(toupper(nm), "_SE"), as.numeric(fit$se), tol = 1e-4)
    expect_manual_num_approx(res, paste0(toupper(nm), "_T2"), as.numeric(fit$tau2), tol = 1e-4)
  }
  expect_manual_num_approx(res, "FE_TH", as.numeric(r_fe$beta), tol = 1e-6)
  expect_manual_num_approx(res, "FE_SE", as.numeric(r_fe$se), tol = 1e-6)
  expect_manual_num_approx(res, "FE_Q", as.numeric(r_fe$QE), tol = 1e-5)
  expect_manual_num_approx(res, "KH_SE", as.numeric(r_kh$se), tol = 1e-5)
  expect_manual_num_approx(res, "KH_P", as.numeric(r_kh$pval), tol = 1e-4)

  # Binary MH & Peto on bcg.dta vs meta::metabin / metafor::rma.peto
  db <- haven::read_dta(oracle_dta("bcg"))
  mb_rr <- meta::metabin(event.e = npost, n.e = npost + nnegt, event.c = nposc, n.c = nposc + nnegc,
                         sm = "RR", method = "MH", common = TRUE, random = FALSE, data = db)
  r_peto <- metafor::rma.peto(ai = npost, bi = nnegt, ci = nposc, di = nnegc, data = db)

  res_b <- run_manual_example(
    c(
      'use "bcg.dta", clear',
      "meta esize npost nnegt nposc nnegc, esize(lnrratio)",
      "meta summarize, common(mhaenszel)",
      'display "MH_TH=" r(theta)',
      'display "MH_SE=" r(se)',
      "meta esize npost nnegt nposc nnegc, esize(lnoratio)",
      "meta summarize, common(peto)",
      'display "PETO_TH=" r(theta)',
      'display "PETO_SE=" r(se)'
    ),
    data = "bcg"
  )
  expect_identical(res_b$status, 0L, info = res_b$output)
  expect_manual_num_approx(res_b, "MH_TH", as.numeric(mb_rr$TE.common), tol = 1e-5)
  expect_manual_num_approx(res_b, "MH_SE", as.numeric(mb_rr$seTE.common), tol = 1e-5)
  expect_manual_num_approx(res_b, "PETO_TH", as.numeric(r_peto$beta), tol = 1e-5)
  expect_manual_num_approx(res_b, "PETO_SE", as.numeric(r_peto$se), tol = 1e-5)
})

test_that("R oracle 3: meta regress vs metafor::rma(mods = ...)", {
  db <- haven::read_dta(oracle_dta("bcgset"))
  r_reml <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "REML", data = db)
  r_dl <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "DL", data = db)
  r_fe <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "FE", data = db)
  r_kh <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "REML", test = "knha", data = db)

  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta regress latitude",
      'display "R_B=" _b[latitude]',
      'display "R_SE=" _se[latitude]',
      'display "R_T2=" e(tau2)',
      'display "R_QRES=" e(Q_res)',
      "meta regress latitude, random(dlaird)",
      'display "D_B=" _b[latitude]',
      'display "D_T2=" e(tau2)',
      "meta regress latitude, fixed",
      'display "F_B=" _b[latitude]',
      'display "F_SE=" _se[latitude]',
      "meta regress latitude, se(khartung)",
      'display "K_SE=" _se[latitude]',
      'display "K_F=" e(F)'
    ),
    data = "bcgset"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", as.numeric(r_reml$beta[2]), tol = 1e-5)
  expect_manual_num_approx(res, "R_SE", as.numeric(r_reml$se[2]), tol = 1e-5)
  expect_manual_num_approx(res, "R_T2", as.numeric(r_reml$tau2), tol = 1e-4)
  expect_manual_num_approx(res, "R_QRES", as.numeric(r_reml$QE), tol = 1e-4)
  expect_manual_num_approx(res, "D_B", as.numeric(r_dl$beta[2]), tol = 1e-5)
  expect_manual_num_approx(res, "D_T2", as.numeric(r_dl$tau2), tol = 1e-4)
  expect_manual_num_approx(res, "F_B", as.numeric(r_fe$beta[2]), tol = 1e-5)
  expect_manual_num_approx(res, "F_SE", as.numeric(r_fe$se[2]), tol = 1e-5)
  expect_manual_num_approx(res, "K_SE", as.numeric(r_kh$se[2]), tol = 1e-5)
  expect_manual_num_approx(res, "K_F", as.numeric(r_kh$QM), tol = 1e-3)
})

test_that("R oracle 4: meta bias (Egger) and meta trimfill vs metafor", {
  dp <- haven::read_dta(oracle_dta("pupiliqset"))
  m_re <- metafor::rma(yi = stdmdiff, sei = se, method = "REML", data = dp)
  eg_re <- metafor::regtest(m_re, model = "rma", predictor = "sei")
  m_fe <- metafor::rma(yi = stdmdiff, sei = se, method = "FE", data = dp)
  eg_trad <- metafor::regtest(m_fe, model = "lm", predictor = "sei")

  res_b <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "meta bias, egger",
      'display "EG_Z=" r(z)',
      'display "EG_P=" r(p)',
      "meta bias, egger traditional",
      'display "ET_T=" r(t)',
      'display "ET_P=" r(p)'
    ),
    data = "pupiliqset"
  )
  expect_identical(res_b$status, 0L, info = res_b$output)
  expect_manual_num_approx(res_b, "EG_Z", as.numeric(eg_re$zval), tol = 1e-3)
  expect_manual_num_approx(res_b, "EG_P", as.numeric(eg_re$pval), tol = 1e-3)
  expect_manual_num_approx(res_b, "ET_T", as.numeric(eg_trad$zval), tol = 1e-3)
  expect_manual_num_approx(res_b, "ET_P", as.numeric(eg_trad$pval), tol = 1e-3)

  # Trim-and-fill (L0 linear & R0 run) on metatrim.dta vs metafor::trimfill
  dt <- haven::read_dta(oracle_dta("metatrim"))
  m_t <- metafor::rma(yi = stdmdiff, sei = se, method = "FE", data = dt)
  tf_l0 <- metafor::trimfill(m_t, estimator = "L0", side = "left")
  tf_r0 <- metafor::trimfill(m_t, estimator = "R0", side = "left")

  res_tf <- run_manual_example(
    c(
      'use "metatrim.dta", clear',
      "meta set stdmdiff se, fixed",
      "meta trimfill, estimator(linear) left",
      'display "L0_K=" r(K_imputed)',
      "meta trimfill, estimator(run) left",
      'display "R0_K=" r(K_imputed)'
    ),
    data = "metatrim"
  )
  expect_identical(res_tf$status, 0L, info = res_tf$output)
  expect_manual_num_approx(res_tf, "L0_K", as.numeric(tf_l0$k0), tol = 1e-12)
  expect_manual_num_approx(res_tf, "R0_K", as.numeric(tf_r0$k0), tol = 1e-12)
})

test_that("R oracle 5: meta psycorr bare-bones and ME corrections vs exact R", {
  du <- haven::read_dta(oracle_dta("mapsycorr_uvirr"))
  k <- nrow(du); r <- du$rho; n <- du$n
  rbar <- sum(n * r) / sum(n)
  v_obs <- (1 - rbar^2)^2 / (n - 1)
  th_bb <- sum(n * r) / sum(n)
  vr_bb <- (k / (k - 1)) * sum(n * (r - th_bb)^2) / sum(n)
  ve_bb <- sum(n * v_obs) / sum(n)
  tau2_bb <- max(0, vr_bb - ve_bb)

  att_me <- sqrt(du$rxxr * du$ryyr)
  r_me <- r / att_me
  v_me <- v_obs / att_me^2
  w_me <- n * att_me^2
  th_me <- sum(w_me * r_me) / sum(w_me)
  vr_me <- (k / (k - 1)) * sum(w_me * (r_me - th_me)^2) / sum(w_me)
  ve_me <- sum(w_me * v_me) / sum(w_me)
  tau2_me <- max(0, vr_me - ve_me)

  res <- run_manual_example(
    c(
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n, studylabel(studylbl)",
      "meta summarize",
      'display "BB_TH=" r(theta)',
      'display "BB_T2=" r(tau2)',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) studylabel(studylbl)",
      "meta summarize",
      'display "ME_TH=" r(theta)',
      'display "ME_T2=" r(tau2)'
    ),
    data = "mapsycorr_uvirr"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "BB_TH", th_bb, tol = 1e-5)
  expect_manual_num_approx(res, "BB_T2", tau2_bb, tol = 1e-5)
  expect_manual_num_approx(res, "ME_TH", th_me, tol = 1e-5)
  expect_manual_num_approx(res, "ME_T2", tau2_me, tol = 1e-5)
})

test_that("R oracle 6: meta meregress & meta multilevel 2- and 3-level REML vs metafor::rma.mv", {
  # 2-level pupiliqset.dta
  dp <- haven::read_dta(oracle_dta("pupiliqset"))
  dp$id <- seq_len(nrow(dp))
  m2 <- metafor::rma.mv(yi = stdmdiff, V = se^2, mods = ~ weeks, random = ~ 1 | id, method = "REML", data = dp)
  res2 <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "meta meregress stdmdiff weeks || study:, essevariable(se)",
      'display "M2_B0=" _b[stdmdiff:_cons]',
      'display "M2_BW=" _b[stdmdiff:weeks]'
    ),
    data = "pupiliqset"
  )
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_num_approx(res2, "M2_B0", as.numeric(m2$beta[1]), tol = 1e-4)
  expect_manual_num_approx(res2, "M2_BW", as.numeric(m2$beta[2]), tol = 1e-4)

  # 3-level schoolcal.dta (matches metafor::rma.mv beta, BLUPs, and diagnostic SEs)
  sc <- haven::read_dta(oracle_dta("schoolcal"))
  m3 <- metafor::rma.mv(yi = stdmdiff, V = var, random = ~ 1 | district / school, method = "REML", data = sc)
  re3 <- metafor::ranef(m3)

  res3 <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "meta multilevel stdmdiff, relevels(district school) esvarvariable(var)",
      'display "M3_B0=" _b[stdmdiff:_cons]',
      'display "M3_LL=" e(ll)',
      "predict double uc*, reffects reses(se_uc*)",
      "predict double ud*, reffects reses(se_ud*, diagnostic)",
      'display "U3_1=" uc1[1]',
      'display "SEUC3_1=" se_uc1[1]',
      'display "SEUD3_1=" se_ud1[1]'
    ),
    data = "schoolcal"
  )
  expect_identical(res3$status, 0L, info = res3$output)
  expect_manual_num_approx(res3, "M3_B0", as.numeric(m3$beta[1]), tol = 1e-4)
  expect_manual_num_approx(res3, "U3_1", as.numeric(re3$district$intrcpt[1]), tol = 1e-4)
  # metafor::ranef() reports comparative SEs; verify both comparative & diagnostic identity
  comp_se <- as.numeric(re3$district$se[1])
  diag_se <- sqrt(as.numeric(m3$sigma2[1]) - comp_se^2)
  expect_manual_num_approx(res3, "SEUC3_1", comp_se, tol = 1e-4)
  expect_manual_num_approx(res3, "SEUD3_1", diag_se, tol = 1e-4)
})

test_that("R oracle 7: meta mvregress REML, FE, JWR (mixmeta mm), and missing data vs mixmeta", {
  # Complete bivariate data: periodontal.dta
  pe <- haven::read_dta(oracle_dta("periodontal"))
  S_pe <- as.matrix(pe[, c("v11", "v12", "v22")])
  X_pe <- kronecker(cbind(pe$pubyear, 1), diag(2))

  mm_reml <- mixmeta::mixmeta(cbind(y1, y2) ~ pubyear, S = S_pe, method = "reml", data = pe)
  mm_fe <- mixmeta::mixmeta(cbind(y1, y2) ~ pubyear, S = S_pe, method = "fixed", data = pe)
  mm_jwr <- mixmeta::mixmeta(cbind(y1, y2) ~ pubyear, S = S_pe, method = "mm", data = pe)
  ll_reml_stata <- as.numeric(logLik(mm_reml)) - 0.5 * as.numeric(determinant(t(X_pe) %*% X_pe, logarithm = TRUE)$modulus)

  res_pe <- run_manual_example(
    c(
      'use "periodontal.dta", clear',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(reml)",
      'display "REML_LL=" e(ll)',
      'display "REML_B1=" _b[y1:pubyear]',
      'display "REML_B2=" _b[y2:pubyear]',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) fixed",
      'display "FE_LL=" e(ll)',
      'display "FE_B1=" _b[y1:pubyear]',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(jwriley)",
      'display "JWR_B1=" _b[y1:pubyear]',
      "matrix Sig = e(Sigma)",
      'display "JWR_S1=" sqrt(Sig[1,1])',
      'display "JWR_S2=" sqrt(Sig[2,2])',
      'display "JWR_R=" Sig[1,2] / sqrt(Sig[1,1] * Sig[2,2])'
    ),
    data = "periodontal"
  )
  expect_identical(res_pe$status, 0L, info = res_pe$output)
  expect_manual_num_approx(res_pe, "REML_LL", ll_reml_stata, tol = 1e-4)
  expect_manual_num_approx(res_pe, "REML_B1", as.numeric(coef(mm_reml)["y1.pubyear"]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "REML_B2", as.numeric(coef(mm_reml)["y2.pubyear"]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "FE_LL", as.numeric(logLik(mm_fe)), tol = 1e-4)
  expect_manual_num_approx(res_pe, "FE_B1", as.numeric(coef(mm_fe)["y1.pubyear"]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "JWR_B1", as.numeric(coef(mm_jwr)["y1.pubyear"]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "JWR_S1", sqrt(mm_jwr$Psi[1, 1]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "JWR_S2", sqrt(mm_jwr$Psi[2, 2]), tol = 1e-4)
  expect_manual_num_approx(res_pe, "JWR_R", mm_jwr$Psi[1, 2] / sqrt(mm_jwr$Psi[1, 1] * mm_jwr$Psi[2, 2]), tol = 1e-4)

  # Missing outcomes: smokecess.dta (sparse data -> use identified independent covariance)
  sm <- haven::read_dta(oracle_dta("smokecess"))
  S_sm <- as.matrix(sm[, c("vbb", "vbc", "vbd", "vcc", "vcd", "vdd")])
  mm_sm <- mixmeta::mixmeta(cbind(yb, yc, yd) ~ 1, S = S_sm, method = "reml", bscov = "diag", data = sm)
  # Observed counts per outcome for constant-only X'X adjustment
  n_per_out <- colSums(!is.na(sm[, c("yb", "yc", "yd")]))
  ll_sm_stata <- as.numeric(logLik(mm_sm)) - 0.5 * sum(log(n_per_out))

  res_sm <- run_manual_example(
    c(
      'use "smokecess.dta", clear',
      "meta mvregress yb yc yd, wcovvariables(vbb vbc vbd vcc vcd vdd) random(reml, covariance(independent))",
      'display "SM_LL=" e(ll)',
      'display "SM_B1=" _b[yb:_cons]',
      'display "SM_B2=" _b[yc:_cons]',
      'display "SM_B3=" _b[yd:_cons]'
    ),
    data = "smokecess"
  )
  expect_identical(res_sm$status, 0L, info = res_sm$output)
  expect_manual_num_approx(res_sm, "SM_LL", ll_sm_stata, tol = 1e-4)
  expect_manual_num_approx(res_sm, "SM_B1", as.numeric(coef(mm_sm)["yb"]), tol = 1e-4)
  expect_manual_num_approx(res_sm, "SM_B2", as.numeric(coef(mm_sm)["yc"]), tol = 1e-4)
  expect_manual_num_approx(res_sm, "SM_B3", as.numeric(coef(mm_sm)["yd"]), tol = 1e-4)
})

test_that("R oracle 8: predict rstandard and conditional residual SE after meta regress vs metafor::rma", {
  db <- haven::read_dta(oracle_dta("bcgset"))
  r_reml <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "REML", data = db)
  r_fe <- metafor::rma(yi = `_meta_es`, sei = `_meta_se`, mods = ~ latitude, method = "FE", data = db)
  z_reml <- as.numeric(stats::rstandard(r_reml)$z)
  z_fe <- as.numeric(stats::rstandard(r_fe)$z)

  # Compute exact conditional residual SE under REML: (1 - lambda) * sqrt(v_star - q_i)
  X <- cbind(db$latitude, 1)
  vi <- db$`_meta_se`^2
  vstar <- vi + as.numeric(r_reml$tau2)
  V_beta <- solve(t(X) %*% diag(1 / vstar) %*% X)
  q_i <- rowSums((X %*% V_beta) * X)
  lam <- as.numeric(r_reml$tau2) / vstar
  se_res_expected <- (1 - lam) * sqrt(vstar - q_i)

  # Fixed multiplicative dispersion phi & rstandard
  e_fe <- as.numeric(residuals(r_fe))
  phi_fe <- sum(e_fe^2 / vi) / (nrow(db) - 2)
  vstar_fe <- vi
  V_beta_fe <- solve(t(X) %*% diag(1 / vstar_fe) %*% X)
  h_fe <- rowSums((X %*% V_beta_fe) * X) / vstar_fe
  z_mult <- e_fe / sqrt(phi_fe * vstar_fe * (1 - h_fe))

  cmds <- c(
    'use "bcgset.dta", clear',
    "meta regress latitude",
    "predict double rs_reml, rstandard",
    "predict double res_reml, residuals se(se_res_reml)",
    "meta regress latitude, fixed",
    "predict double rs_fe, rstandard",
    "meta regress latitude, fixed multiplicative",
    "predict double rs_mult, rstandard"
  )
  for (i in c(1, 5, 13)) {
    cmds <- c(
      cmds,
      sprintf('display "RS_REML_%d=" rs_reml[%d]', i, i),
      sprintf('display "SERES_REML_%d=" se_res_reml[%d]', i, i),
      sprintf('display "RS_FE_%d=" rs_fe[%d]', i, i),
      sprintf('display "RS_MULT_%d=" rs_mult[%d]', i, i)
    )
  }
  res <- run_manual_example(cmds, data = "bcgset")
  expect_identical(res$status, 0L, info = res$output)
  for (i in c(1, 5, 13)) {
    expect_manual_num_approx(res, paste0("RS_REML_", i), z_reml[i], tol = 1e-4)
    expect_manual_num_approx(res, paste0("SERES_REML_", i), se_res_expected[i], tol = 1e-4)
    expect_manual_num_approx(res, paste0("RS_FE_", i), z_fe[i], tol = 1e-4)
    expect_manual_num_approx(res, paste0("RS_MULT_", i), z_mult[i], tol = 1e-4)
  }
})
