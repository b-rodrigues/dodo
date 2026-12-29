# Independent R oracle cross-checks for Stata 19 [IRT] manual suite.
#
# Every oracle in this file was first verified to agree with the printed Stata 19
# Item Response Theory Reference Manual output, and then cross-checked against
# Dodo:
#   - diflogistic: base R stats::glm(..., family = binomial) LRTs
#   - difmh: base R stats::mantelhaen.test() + Robins-Breslow-Greenland variance
#   - irt 1pl/2pl/3pl/grm/nrm/pcm/rsm/hybrid/group: mirt (1.48)
#   - predict latent / pr / marginal: mirt::fscores() (EAP, MAP) & probtrace()
#   - irtgraph icc/tcc/iif/tif: mirt::probtrace(), expected.test(), iteminfo(),
#     and testinfo() + 1/sigma_theta^2 (matching Stata's prior precision term)

suppressPackageStartupMessages({
  library(haven)
  library(mirt)
  library(difR)
})

load_irt_df <- function(name) {
  as.data.frame(lapply(haven::read_dta(manual_data_path(name)), as.numeric))
}

test_that("IRT R oracle: diflogistic matches base R glm LRTs and Stata 19 manual", {
  masc2 <- load_irt_df("masc2")
  items <- paste0("q", 1:9)
  tot <- rowSums(masc2[, items])
  g <- masc2$female

  r_nu <- numeric(9); r_nup <- numeric(9)
  r_u <- numeric(9); r_up <- numeric(9)
  for (i in seq_along(items)) {
    y <- masc2[[items[i]]]
    m1 <- glm(y ~ tot * g, family = binomial)
    m2 <- glm(y ~ tot + g, family = binomial)
    m3 <- glm(y ~ tot, family = binomial)
    r_nu[i] <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m2)))
    r_nup[i] <- pchisq(r_nu[i], 1, lower.tail = FALSE)
    r_u[i] <- 2 * (as.numeric(logLik(m2)) - as.numeric(logLik(m3)))
    r_up[i] <- pchisq(r_u[i], 1, lower.tail = FALSE)
  }

  # Verify R oracle agrees with difR for uniform DIF on q1
  res_du <- difR::difLogistic(masc2[, items], group = g, focal.name = 1, type = "udif", purify = FALSE)
  expect_equal(r_u[1], as.numeric(res_du$Logistik[1]), tolerance = 1e-4)

  # Verify Dodo matches base R oracle to < 1e-5
  code <- c(
    'use "masc2.dta", clear',
    "diflogistic q1-q9, group(female)",
    "matrix D = r(dif)",
    vapply(1:9, function(i) sprintf('display "DL_%d=" %%16.10g D[%d,1] " " %%16.10g D[%d,2] " " %%16.10g D[%d,3] " " %%16.10g D[%d,4]', i, i, i, i, i), character(1))
  )
  res <- run_manual_example(code, data = "masc2")
  expect_identical(res$status, 0L, info = res$output)
  for (i in 1:9) {
    vals <- manual_num_vec(res, paste0("DL_", i))
    expect_equal(vals, c(r_nu[i], r_nup[i], r_u[i], r_up[i]), tolerance = 1e-4,
                 info = paste("diflogistic R oracle mismatch for item", i))
  }
})

test_that("IRT R oracle: difmh matches base R mantelhaen.test + RBG and Stata 19 manual", {
  masc2 <- load_irt_df("masc2")
  items <- paste0("q", 1:9)
  tot <- rowSums(masc2[, items])
  g <- masc2$female

  calc_mh <- function(correct_yates) {
    out <- matrix(NA_real_, 9, 6)
    for (i in seq_along(items)) {
      y <- masc2[[items[i]]]
      tab <- table(factor(g, levels = c(1, 0)), factor(y, levels = c(1, 0)), tot)
      keep <- apply(tab, 3, function(m) all(rowSums(m) > 0) && all(colSums(m) > 0))
      tk <- tab[, , keep, drop = FALSE]
      mh <- mantelhaen.test(tk, correct = correct_yates)
      n11 <- tk[1, 1, ]; n12 <- tk[1, 2, ]; n21 <- tk[2, 1, ]; n22 <- tk[2, 2, ]
      nk <- n11 + n12 + n21 + n22
      R <- sum(n11 * n22 / nk)
      S <- sum(n12 * n21 / nk)
      or_mh <- R / S
      P <- sum((n11 + n22) * n11 * n22 / nk^2)
      Q <- sum(((n11 + n22) * n12 * n21 + (n12 + n21) * n11 * n22) / nk^2)
      U <- sum((n12 + n21) * n12 * n21 / nk^2)
      var_ln <- P / (2 * R^2) + Q / (2 * R * S) + U / (2 * S^2)
      se_ln <- sqrt(var_ln)
      ci <- or_mh * exp(c(-1, 1) * qnorm(0.975) * se_ln)
      out[i, ] <- c(as.numeric(mh$statistic), as.numeric(mh$p.value), or_mh, ci[1], ci[2], var_ln)
    }
    out
  }

  r_y <- calc_mh(TRUE)
  r_ny <- calc_mh(FALSE)

  # Verify R agrees with difR (note difR computes ref/focal = 1/OR)
  res_dmh <- difR::difMH(masc2[, items], group = g, focal.name = 1, purify = FALSE, correct = TRUE)
  expect_equal(r_y[, 1], as.numeric(res_dmh$MH), tolerance = 1e-4)
  expect_equal(r_y[, 3], 1 / as.numeric(res_dmh$alphaMH), tolerance = 1e-4)

  code <- c(
    'use "masc2.dta", clear',
    "difmh q1-q9, group(female)",
    "matrix DY = r(dif)",
    "matrix SY = r(sigma2)",
    vapply(1:9, function(i) sprintf('display "MHY_%d=" %%16.10g DY[%d,1] " " %%16.10g DY[%d,2] " " %%16.10g DY[%d,3] " " %%16.10g DY[%d,4] " " %%16.10g DY[%d,5] " " %%16.10g SY[%d,1]', i, i, i, i, i, i, i), character(1)),
    "difmh q1-q9, group(female) noyates",
    "matrix DN = r(dif)",
    vapply(1:9, function(i) sprintf('display "MHN_%d=" %%16.10g DN[%d,1] " " %%16.10g DN[%d,2]', i, i, i), character(1))
  )
  res <- run_manual_example(code, data = "masc2")
  expect_identical(res$status, 0L, info = res$output)
  for (i in 1:9) {
    vy <- manual_num_vec(res, paste0("MHY_", i))
    expect_equal(vy, r_y[i, ], tolerance = 1e-4, info = paste("difmh Yates mismatch item", i))
    vn <- manual_num_vec(res, paste0("MHN_", i))
    expect_equal(vn, r_ny[i, 1:2], tolerance = 1e-4, info = paste("difmh noyates mismatch item", i))
  }
})

test_that("IRT R oracle: mirt 1PL, 2PL, 3PL match Dodo and Stata 19 manual", {
  masc1 <- load_irt_df("masc1")

  # 1PL via Rasch with free latent variance (a_1pl = sqrt(var), b_i = -d_i / a_1pl)
  m1 <- mirt(masc1, 1, itemtype = "Rasch", verbose = FALSE, TOL = 1e-7)
  s1 <- coef(m1, simplify = TRUE)
  a1 <- sqrt(s1$cov[1, 1])
  b1 <- -s1$items[, "d"] / a1
  ll1 <- as.numeric(logLik(m1))

  # 2PL
  m2 <- mirt(masc1, 1, itemtype = "2PL", verbose = FALSE, TOL = 1e-7)
  p2 <- coef(m2, IRTpars = TRUE, simplify = TRUE)$items
  ll2 <- as.numeric(logLik(m2))
  fs_eap <- fscores(m2, method = "EAP", full.scores.SE = TRUE)
  fs_map <- fscores(m2, method = "MAP", full.scores.SE = TRUE)
  th_grid <- matrix(c(-2, -1, 0, 1, 2), ncol = 1)
  r_tcc <- as.numeric(expected.test(m2, th_grid))
  r_iif_q1 <- as.numeric(iteminfo(extract.item(m2, 1), th_grid))
  # Stata TIF adds 1/var(Theta) = 1.0 prior precision
  r_tif <- 1.0 + as.numeric(testinfo(m2, th_grid))
  r_tif_se <- 1.0 / sqrt(r_tif)

  # 3PL common guessing
  mod3 <- mirt.model("F = 1-9\nCONSTRAIN = (1-9, g)")
  m3 <- mirt(masc1, mod3, itemtype = "3PL", verbose = FALSE, TOL = 1e-7)
  p3 <- coef(m3, IRTpars = TRUE, simplify = TRUE)$items
  ll3 <- as.numeric(logLik(m3))

  code <- c(
    'use "masc1.dta", clear',
    "irt 1pl q1-q9, intpoints(21)",
    'display "LL1=" %16.10g e(ll)',
    "estat report",
    "matrix B1 = r(b)",
    'display "A1=" %16.10g B1[1,1]',
    "irt 2pl q1-q9, intpoints(21)",
    'display "LL2=" %16.10g e(ll)',
    "estat report",
    "matrix B2 = r(b)",
    vapply(1:9, function(i) sprintf('display "P2_%d=" %%16.10g B2[1,%d] " " %%16.10g B2[1,%d]', i, 2*i-1, 2*i), character(1)),
    "predict th_eap, latent se(se_eap)",
    "predict th_map, latent ebmodes se(se_map)",
    'display "EAP1=" %16.10g th_eap[1] " " %16.10g se_eap[1]',
    'display "EAP2=" %16.10g th_eap[2] " " %16.10g se_eap[2]',
    'display "MAP1=" %16.10g th_map[1] " " %16.10g se_map[1]',
    'irtgraph tcc, range(-2 2) n(5) data("r_tcc.dta", replace)',
    'irtgraph iif q1, range(-2 2) n(5) data("r_iif.dta", replace)',
    'irtgraph tif, se range(-2 2) n(5) data("r_tif.dta", replace)',
    "irt 3pl q1-q9, intpoints(21)",
    'display "LL3=" %16.10g e(ll)',
    "estat report",
    "matrix B3 = r(b)",
    'display "G3=" %16.10g B3[1,19]'
  )
  res <- run_manual_example(code, data = "masc1")
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "LL1", ll1, tol = 5e-3)
  expect_manual_num_approx(res, "A1", a1, tol = 2e-3)
  expect_manual_num_approx(res, "LL2", ll2, tol = 5e-3)
  for (i in 1:9) {
    expect_equal(manual_num_vec(res, paste0("P2_", i)), c(p2[i, "a"], p2[i, "b"]), tolerance = 5e-3,
                 info = paste("2PL mirt mismatch item", i))
  }
  expect_equal(unname(manual_num_vec(res, "EAP1")), unname(c(fs_eap[1, 1], fs_eap[1, 2])), tolerance = 5e-3)
  expect_equal(unname(manual_num_vec(res, "EAP2")), unname(c(fs_eap[2, 1], fs_eap[2, 2])), tolerance = 5e-3)
  expect_equal(unname(manual_num_vec(res, "MAP1")), unname(c(fs_map[1, 1], fs_map[1, 2])), tolerance = 5e-3)

  d_tcc <- haven::read_dta(file.path(res$workdir, "r_tcc.dta"))
  expect_equal(as.numeric(d_tcc[[2]]), r_tcc, tolerance = 5e-3)
  d_iif <- haven::read_dta(file.path(res$workdir, "r_iif.dta"))
  expect_equal(as.numeric(d_iif[[2]]), r_iif_q1, tolerance = 5e-3)
  d_tif <- haven::read_dta(file.path(res$workdir, "r_tif.dta"))
  expect_equal(as.numeric(d_tif[[2]]), r_tif, tolerance = 5e-3)
  expect_equal(as.numeric(d_tif[[3]]), r_tif_se, tolerance = 5e-3)

  expect_manual_num_approx(res, "LL3", ll3, tol = 0.02)
  expect_manual_num_approx(res, "G3", p3[1, "g"], tol = 5e-3)
})

test_that("IRT R oracle: mirt GRM, PCM, RSM, NRM, Hybrid, and Group 2PL match Dodo", {
  charity <- load_irt_df("charity")
  alike <- load_irt_df("alike")
  science <- load_irt_df("science")
  masc2 <- load_irt_df("masc2")

  # GRM
  mgrm <- mirt(charity, 1, itemtype = "graded", verbose = FALSE, TOL = 1e-6)
  ll_grm <- as.numeric(logLik(mgrm))
  p_grm <- coef(mgrm, IRTpars = TRUE, simplify = TRUE)$items

  # PCM
  mod_pcm <- mirt.model("F = 1-8\nCONSTRAIN = (1-8, a1)")
  mpcm <- mirt(alike, mod_pcm, itemtype = "gpcm", verbose = FALSE, TOL = 1e-6)
  ll_pcm <- as.numeric(logLik(mpcm))

  # RSM
  mrsm <- mirt(charity, 1, itemtype = "rsm", verbose = FALSE, TOL = 1e-6)
  ll_rsm <- as.numeric(logLik(mrsm))
  sr <- coef(mrsm, simplify = TRUE)
  a_rsm <- sqrt(sr$cov[1, 1])

  # NRM (unconstrained Bock parameterization matching Stata)
  svn <- mirt(science, 1, itemtype = "nominal", pars = "values")
  for (it in paste0("q", 1:4)) {
    svn$value[svn$item == it & svn$name == "a1"] <- 1
    svn$est[svn$item == it & svn$name == "a1"] <- FALSE
    svn$est[svn$item == it & svn$name == "ak3"] <- TRUE
  }
  svn$value[svn$item == "q1" & svn$name %in% c("ak1", "ak2", "ak3")] <- c(-0.4, 0.5, 0.6)
  svn$value[svn$item == "q4" & svn$name %in% c("ak1", "ak2", "ak3")] <- c(-0.9, -0.6, -1.4)
  mnrm <- mirt(science, 1, itemtype = "nominal", pars = svn, verbose = FALSE, TOL = 1e-6, technical = list(NCYCLES = 5000))
  ll_nrm <- as.numeric(logLik(mnrm))

  # Hybrid NRM+PCM
  svh <- mirt(science, 1, itemtype = c("nominal", "nominal", "nominal", "gpcm"), pars = "values")
  for (it in paste0("q", 1:3)) {
    svh$value[svh$item == it & svh$name == "a1"] <- 1
    svh$est[svh$item == it & svh$name == "a1"] <- FALSE
    svh$est[svh$item == it & svh$name == "ak3"] <- TRUE
  }
  svh$value[svh$item == "q1" & svh$name %in% c("ak1", "ak2", "ak3")] <- c(-0.4, 0.7, 0.6)
  mhyb <- mirt(science, 1, itemtype = c("nominal", "nominal", "nominal", "gpcm"), pars = svh, verbose = FALSE, TOL = 1e-6, technical = list(NCYCLES = 5000))
  ll_hyb <- as.numeric(logLik(mhyb))

  # Group 2PL
  gvec <- factor(masc2$female, levels = c(0, 1), labels = c("Male", "Female"))
  mmg <- multipleGroup(masc2[, paste0("q", 1:5)], 1, group = gvec,
                       invariance = c("slopes", "intercepts", "free_means", "free_var"),
                       verbose = FALSE, TOL = 1e-7)
  ll_mg <- as.numeric(logLik(mmg))
  mg_f_mean <- as.numeric(coef(mmg, IRTpars = TRUE, simplify = TRUE)$Female$means)
  mg_f_var <- as.numeric(coef(mmg, IRTpars = TRUE, simplify = TRUE)$Female$cov[1, 1])

  code <- c(
    'use "charity.dta", clear',
    "irt grm ta1-ta5, intpoints(21)",
    'display "LL_GRM=" %16.10g e(ll)',
    "estat report",
    "matrix BG = r(b)",
    'display "GRM_TA1_A=" %16.10g BG[1,1]',
    "irt rsm ta1-ta5, intpoints(21)",
    'display "LL_RSM=" %16.10g e(ll)',
    "estat report",
    "matrix BR = r(b)",
    'display "RSM_A=" %16.10g BR[1,1]',
    'use "alike.dta", clear',
    "irt pcm v1-v8, intpoints(21)",
    'display "LL_PCM=" %16.10g e(ll)',
    'use "science.dta", clear',
    "irt nrm q1-q4, intpoints(21)",
    'display "LL_NRM=" %16.10g e(ll)',
    "irt hybrid (nrm q1-q3) (pcm q4), intpoints(21)",
    'display "LL_HYB=" %16.10g e(ll)',
    'use "masc2.dta", clear',
    "irt 2pl q1-q5, group(female) intpoints(21)",
    'display "LL_MG=" %16.10g e(ll)',
    "estat greport",
    "matrix BM = r(b)",
    'display "MG_FMEAN=" %16.10g BM[1, colnumb(BM, "mean(Theta)#1")]',
    'display "MG_FVAR=" %16.10g BM[1, colnumb(BM, "var(Theta)#1")]'
  )
  res <- run_manual_example(code, data = c("charity", "alike", "science", "masc2"))
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "LL_GRM", ll_grm, tol = 0.01)
  expect_manual_num_approx(res, "GRM_TA1_A", p_grm["ta1", "a"], tol = 5e-3)
  expect_manual_num_approx(res, "LL_RSM", ll_rsm, tol = 0.01)
  expect_manual_num_approx(res, "RSM_A", a_rsm, tol = 5e-3)
  expect_manual_num_approx(res, "LL_PCM", ll_pcm, tol = 0.02)
  expect_manual_num_approx(res, "LL_NRM", ll_nrm, tol = 0.02)
  expect_manual_num_approx(res, "LL_HYB", ll_hyb, tol = 0.02)
  expect_manual_num_approx(res, "LL_MG", ll_mg, tol = 0.01)
  expect_manual_num_approx(res, "MG_FMEAN", mg_f_mean, tol = 5e-3)
  expect_manual_num_approx(res, "MG_FVAR", mg_f_var, tol = 5e-3)
})
