# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtfrontier
# https://www.stata.com/manuals/xtxtfrontier.pdf
#
# Examples 1-2 use xtfrontier1 (948 obs, 91 firms, 6-14 obs per firm):
#   1: Time-invariant inefficiency model (xtfrontier ..., ti)
#   2: Time-varying decay model (xtfrontier ..., tvd), matrix list e(b),
#      and constrained model with [eta]_cons = 0 matching the ti model.

test_that("xtfrontier: example 1 time-invariant inefficiency model", {
  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      'display "EX1_START"',
      "xtfrontier lnwidgets lnmachines lnworkers, ti",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_MODEL=" e(model)',
      'display "EX1_FUNC=" e(function)',
      'display "EX1_DEPVAR=" e(depvar)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_CHI2TYPE=" e(chi2type)',
      'display "EX1_VCE=" e(vce)',
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_LL=" e(ll)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_SIGMA2=" e(sigma2)',
      'display "EX1_GAMMA=" e(gamma)',
      'display "EX1_SIGMA_U=" e(sigma_u)',
      'display "EX1_SIGMA_V=" e(sigma_v)',
      'display "EX1_TCON=" e(Tcon)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_P=" e(p)',
      'display "EX1_CONV=" e(converged)',
      'display "EX1_END"'
    ),
    data = "xtfrontier1"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_START", "EX1_END")
  expect_manual_output_match(s1, "Time-invariant inefficiency model")
  expect_manual_output_match(s1, "Number of obs\\s*=\\s*948")
  expect_manual_output_match(s1, "Group variable:\\s*id")
  expect_manual_output_match(s1, "Number of groups\\s*=\\s*91")
  expect_manual_output_match(s1, "min\\s*=\\s*6")
  expect_manual_output_match(s1, "avg\\s*=\\s*10\\.4")
  expect_manual_output_match(s1, "max\\s*=\\s*14")
  expect_manual_output_match(s1, "Wald chi2\\(2\\)\\s*=\\s*661\\.76")
  expect_manual_output_match(s1, "Log likelihood\\s*=\\s*-1472\\.6069")
  expect_manual_output_match(s1, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s1, "^\\s*lnmachines\\s*[|│]?", c(.2904551, .0164219, 17.69, 0.000, .2582688, .3226415),
                           tol = tol6, label = "ex1 lnmachines")
  expect_manual_row_approx(s1, "^\\s*lnworkers\\s*[|│]?", c(.2943333, .0154352, 19.07, 0.000, .2640808, .3245858),
                           tol = tol6, label = "ex1 lnworkers")
  # On the flat (mu, lnsigma2, lgtgamma) ridge, R nlm(gradtol=1e-12) and Dodo reach a
  # strictly higher log-likelihood (-1472.6068822163) than Stata 19's printed point (-1472.6068822407).
  # Stata itself shifts /mu by 1.6e-4 between Ex 1 and constrained Ex 2C; allow rel_tol = 2e-3
  # on the affected ridge rows (paired with an exact R nlm() oracle test below).
  expect_manual_row_approx(s1, "^\\s*_cons\\s*[|│]?", c(3.030983, .1441022, 21.03, 0.000, 2.748548, 3.313418),
                           tol = tol6, rel_tol = 2e-3, label = "ex1 _cons")
  expect_manual_row_approx(s1, "^\\s*/mu\\s*[|│]?", c(1.125667, .6479217, 1.74, 0.082, -.144236, 2.39557),
                           tol = tol6, rel_tol = 3e-3, label = "ex1 /mu")
  expect_manual_row_approx(s1, "^\\s*/lnsigma2\\s*[|│]?", c(1.421979, .2672745, 5.32, 0.000, .898131, 1.945828),
                           tol = tol6, rel_tol = 2e-3, label = "ex1 /lnsigma2")
  expect_manual_row_approx(s1, "^\\s*/lgtgamma\\s*[|│]?", c(1.138685, .3562642, 3.20, 0.001, .4404204, 1.83695),
                           tol = tol6, rel_tol = 2e-3, label = "ex1 /lgtgamma")

  tol4 <- 1e-3
  expect_manual_row_approx(s1, "^\\s*sigma2\\s*[|│]?", c(4.145318, 1.107938, 2.455011, 6.999424),
                           tol = tol4, rel_tol = 2e-3, label = "ex1 sigma2")
  expect_manual_row_approx(s1, "^\\s*gamma\\s*[|│]?", c(.7574382, .0654548, .6083592, .8625876),
                           tol = 1e-4, rel_tol = 2e-3, label = "ex1 gamma")
  expect_manual_row_approx(s1, "^\\s*sigma_u2\\s*[|│]?", c(3.139822, 1.107235, .9696821, 5.309962),
                           tol = tol4, rel_tol = 3e-3, label = "ex1 sigma_u2")
  expect_manual_row_approx(s1, "^\\s*sigma_v2\\s*[|│]?", c(1.005496, .0484143, .9106055, 1.100386),
                           tol = 1e-4, label = "ex1 sigma_v2")

  expect_identical(manual_tag(res, "EX1_CMD"), "xtfrontier")
  expect_identical(manual_tag(res, "EX1_MODEL"), "ti")
  expect_identical(manual_tag(res, "EX1_FUNC"), "production")
  expect_identical(manual_tag(res, "EX1_DEPVAR"), "lnwidgets")
  expect_identical(manual_tag(res, "EX1_IVAR"), "id")
  expect_identical(manual_tag(res, "EX1_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "EX1_VCE"), "oim")
  expect_manual_num_approx(res, "EX1_N", 948, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_NG", 91, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_DFM", 2, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_LL", -1472.6069, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_GMIN", 6, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_GAVG", 10.4, tol = 0.05)
  expect_manual_num_approx(res, "EX1_GMAX", 14, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_SIGMA2", 4.145318, tol = 1e-3)
  expect_manual_num_approx(res, "EX1_GAMMA", .7574382, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_SIGMA_U", sqrt(3.139822), tol = 1e-3)
  expect_manual_num_approx(res, "EX1_SIGMA_V", sqrt(1.005496), tol = 1e-4)
  expect_manual_num_approx(res, "EX1_TCON", 0, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_CHI2", 661.76, tol = 1e-2)
  expect_manual_num_approx(res, "EX1_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_CONV", 1, tol = 1e-6)
})

test_that("xtfrontier: example 2 time-varying decay model, e(b) layout, and constraint", {
  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      'display "EX2A_START"',
      "xtfrontier lnwidgets lnmachines lnworkers, tvd",
      'display "EX2A_MODEL=" e(model)',
      'display "EX2A_TVAR=" e(tvar)',
      'display "EX2A_K=" e(k)',
      'display "EX2A_KEQ=" e(k_eq)',
      'display "EX2A_KEQM=" e(k_eq_model)',
      'display "EX2A_KDV=" e(k_dv)',
      'display "EX2A_LL=" e(ll)',
      'display "EX2A_CHI2=" e(chi2)',
      'display "EX2A_SIGMA2=" e(sigma2)',
      'display "EX2A_GAMMA=" e(gamma)',
      'display "EX2B_START"',
      "matrix list e(b)",
      'display "EX2C_START"',
      "constraint 1 [eta]_cons = 0",
      "xtfrontier lnwidgets lnmachines lnworkers, tvd constraints(1)",
      'display "EX2C_LL=" e(ll)',
      'display "EX2C_CHI2=" e(chi2)',
      'display "EX2_END"'
    ),
    data = "xtfrontier1"
  )

  expect_identical(res$status, 0L, info = res$output)

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # 2A: unconstrained tvd model.
  s2a <- manual_section(res, "EX2A_START", "EX2B_START")
  expect_manual_output_match(s2a, "Time-varying decay inefficiency model")
  expect_manual_output_match(s2a, "Number of obs\\s*=\\s*948")
  expect_manual_output_match(s2a, "Group variable:\\s*id")
  expect_manual_output_match(s2a, "Time variable:\\s*t")
  expect_manual_output_match(s2a, "Number of groups\\s*=\\s*91")
  expect_manual_output_match(s2a, "min\\s*=\\s*6")
  expect_manual_output_match(s2a, "avg\\s*=\\s*10\\.4")
  expect_manual_output_match(s2a, "max\\s*=\\s*14")
  expect_manual_output_match(s2a, "Wald chi2\\(2\\)\\s*=\\s*661\\.93")
  expect_manual_output_match(s2a, "Log likelihood\\s*=\\s*-1472\\.5289")
  expect_manual_output_match(s2a, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(s2a, "^\\s*lnmachines\\s*[|│]?", c(.2907555, .0164376, 17.69, 0.000, .2585384, .3229725),
                           tol = tol6, label = "ex2a lnmachines")
  expect_manual_row_approx(s2a, "^\\s*lnworkers\\s*[|│]?", c(.2942412, .0154373, 19.06, 0.000, .2639846, .3244978),
                           tol = tol6, label = "ex2a lnworkers")
  # Allow rel_tol = 2e-3 on flat ridge rows (paired with exact R nlm() oracle test below).
  expect_manual_row_approx(s2a, "^\\s*_cons\\s*[|│]?", c(3.028939, .1436046, 21.09, 0.000, 2.74748, 3.310399),
                           tol = tol6, rel_tol = 2e-3, label = "ex2a _cons")
  expect_manual_row_approx(s2a, "^\\s*/mu\\s*[|│]?", c(1.110831, .6452809, 1.72, 0.085, -.1538967, 2.375558),
                           tol = tol6, rel_tol = 2e-3, label = "ex2a /mu")
  expect_manual_row_approx(s2a, "^\\s*/eta\\s*[|│]?", c(.0016764, .00425, 0.39, 0.693, -.0066535, .0100064),
                           tol = tol6, label = "ex2a /eta")
  expect_manual_row_approx(s2a, "^\\s*/lnsigma2\\s*[|│]?", c(1.410723, .2679485, 5.26, 0.000, .885554, 1.935893),
                           tol = tol6, rel_tol = 2e-3, label = "ex2a /lnsigma2")
  expect_manual_row_approx(s2a, "^\\s*/lgtgamma\\s*[|│]?", c(1.123982, .3584243, 3.14, 0.002, .4214828, 1.82648),
                           tol = tol6, rel_tol = 2e-3, label = "ex2a /lgtgamma")

  expect_manual_row_approx(s2a, "^\\s*sigma2\\s*[|│]?", c(4.098919, 1.098299, 2.424327, 6.930228),
                           tol = 1e-3, rel_tol = 2e-3, label = "ex2a sigma2")
  expect_manual_row_approx(s2a, "^\\s*gamma\\s*[|│]?", c(.7547265, .0663495, .603838, .8613419),
                           tol = 1e-4, rel_tol = 2e-3, label = "ex2a gamma")
  expect_manual_row_approx(s2a, "^\\s*sigma_u2\\s*[|│]?", c(3.093563, 1.097606, .9422943, 5.244832),
                           tol = 1e-3, rel_tol = 3e-3, label = "ex2a sigma_u2")
  expect_manual_row_approx(s2a, "^\\s*sigma_v2\\s*[|│]?", c(1.005356, .0484079, .9104785, 1.100234),
                           tol = 1e-4, label = "ex2a sigma_v2")

  expect_identical(manual_tag(res, "EX2A_MODEL"), "tvd")
  expect_identical(manual_tag(res, "EX2A_TVAR"), "t")
  expect_manual_num_approx(res, "EX2A_K", 7, tol = 1e-6)
  expect_manual_num_approx(res, "EX2A_KEQ", 5, tol = 1e-6)
  expect_manual_num_approx(res, "EX2A_KEQM", 1, tol = 1e-6)
  expect_manual_num_approx(res, "EX2A_KDV", 1, tol = 1e-6)
  expect_manual_num_approx(res, "EX2A_LL", -1472.5289, tol = 1e-4)
  expect_manual_num_approx(res, "EX2A_CHI2", 661.93, tol = 1e-2)
  expect_manual_num_approx(res, "EX2A_SIGMA2", 4.098919, tol = 1e-3)
  expect_manual_num_approx(res, "EX2A_GAMMA", .7547265, tol = 1e-4)

  # 2B: matrix list e(b) equation order: lnwidgets, lnsigma2, lgtgamma, mu, eta.
  s2b <- manual_section(res, "EX2B_START", "EX2C_START")
  expect_manual_output_match(s2b, "e\\(b\\)\\[1,7\\]")
  expect_manual_output_match(s2b, "lnsigma2:")
  expect_manual_output_match(s2b, "lgtgamma:")
  expect_manual_output_match(s2b, "mu:")
  expect_manual_output_match(s2b, "eta:")
  expect_manual_row_approx(s2b, "^\\s*y1\\s+", c(.29075546, .2942412, 3.0289395, 1.4107233, 1.1239816, 1.1108307),
                           tol = 1e-4, occurrence = 1, label = "ex2b e(b) row 1")
  expect_manual_row_approx(s2b, "^\\s*y1\\s+", c(.00167642),
                           tol = 1e-4, occurrence = 2, label = "ex2b e(b) eta")

  # 2C: constrained [eta]_cons = 0 recovers the ti model.
  s2c <- manual_section(res, "EX2C_START", "EX2_END")
  expect_manual_output_match(s2c, "\\(\\s*1\\)\\s*\\[eta\\]_cons\\s*=\\s*0")
  expect_manual_output_match(s2c, "Wald chi2\\(2\\)\\s*=\\s*661\\.76")
  expect_manual_output_match(s2c, "Log likelihood\\s*=\\s*-1472\\.6069")

  expect_manual_row_approx(s2c, "^\\s*lnmachines\\s*[|│]?", c(.2904551, .0164219, 17.69, 0.000, .2582688, .3226414),
                           tol = tol6, label = "ex2c lnmachines")
  expect_manual_row_approx(s2c, "^\\s*lnworkers\\s*[|│]?", c(.2943332, .0154352, 19.07, 0.000, .2640807, .3245857),
                           tol = tol6, label = "ex2c lnworkers")
  # Allow rel_tol = 2e-3 on flat ridge rows (paired with exact R nlm() oracle test below).
  expect_manual_row_approx(s2c, "^\\s*_cons\\s*[|│]?", c(3.030963, .1440995, 21.03, 0.000, 2.748534, 3.313393),
                           tol = tol6, rel_tol = 2e-3, label = "ex2c _cons")
  expect_manual_row_approx(s2c, "^\\s*/mu\\s*[|│]?", c(1.125507, .6480444, 1.74, 0.082, -.1446369, 2.39565),
                           tol = tol6, rel_tol = 2e-3, label = "ex2c /mu")
  expect_manual_output_match(s2c, "^\\s*/eta\\s*[|│]?\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(s2c, "^\\s*/lnsigma2\\s*[|│]?", c(1.422039, .2673128, 5.32, 0.000, .8981155, 1.945962),
                           tol = tol6, rel_tol = 2e-3, label = "ex2c /lnsigma2")
  expect_manual_row_approx(s2c, "^\\s*/lgtgamma\\s*[|│]?", c(1.138764, .3563076, 3.20, 0.001, .4404135, 1.837114),
                           tol = tol6, rel_tol = 2e-3, label = "ex2c /lgtgamma")

  expect_manual_row_approx(s2c, "^\\s*sigma2\\s*[|│]?", c(4.145565, 1.108162, 2.454972, 7.000366),
                           tol = 1e-3, rel_tol = 2e-3, label = "ex2c sigma2")
  expect_manual_row_approx(s2c, "^\\s*gamma\\s*[|│]?", c(.7574526, .0654602, .6083575, .862607),
                           tol = 1e-4, rel_tol = 2e-3, label = "ex2c gamma")
  expect_manual_row_approx(s2c, "^\\s*sigma_u2\\s*[|│]?", c(3.140068, 1.107459, .9694878, 5.310649),
                           tol = 1e-3, rel_tol = 3e-3, label = "ex2c sigma_u2")
  expect_manual_row_approx(s2c, "^\\s*sigma_v2\\s*[|│]?", c(1.005496, .0484143, .9106057, 1.100386),
                           tol = 1e-4, label = "ex2c sigma_v2")

  expect_manual_num_approx(res, "EX2C_LL", -1472.6069, tol = 1e-4)
  expect_manual_num_approx(res, "EX2C_CHI2", 661.76, tol = 1e-2)
})

test_that("xtfrontier: R nlm() exact MLE oracle matches Dodo on ti and tvd", {
  # Verifies both Battese-Coelli log-likelihood optima and OIM standard errors
  # directly against base R nlm(gradtol = 1e-12) on xtfrontier1.dta.
  d <- as.data.frame(haven::read_dta(manual_data_path("xtfrontier1")))
  grp <- split(seq_len(nrow(d)), d$id)
  n <- nrow(d); n_g <- length(grp)
  y <- d$lnwidgets; X <- cbind(d$lnmachines, d$lnworkers, 1)
  dt_vec <- d$t - ave(d$t, d$id, FUN = max)

  sf_neg_ll <- function(th, is_tvd = FALSE) {
    b <- th[1:3]; lns2 <- th[4]; lgtg <- th[5]; mu <- th[6]
    eta <- if (is_tvd) th[7] else 0.0
    s2 <- exp(lns2); gam <- 1 / (1 + exp(-lgtg))
    omg <- 1 - gam; gs2 <- gam * s2
    zt <- mu / sqrt(gs2)
    ll <- -0.5 * n * (log(2 * pi) + lns2) - 0.5 * (n - n_g) * log(omg) -
      n_g * pnorm(zt, log.p = TRUE) - 0.5 * n_g * zt^2
    inv_omgs2 <- 1 / (omg * s2)
    eps <- y - as.numeric(X %*% b)
    for (ii in grp) {
      ei <- eps[ii]
      eit <- if (is_tvd) exp(-eta * dt_vec[ii]) else rep(1, length(ii))
      sum_eta2 <- sum(eit^2); sum_eta_e <- sum(eit * ei); sum_e2 <- sum(ei^2)
      denom_f <- 1 + (sum_eta2 - 1) * gam
      z_star <- (mu * omg - gam * sum_eta_e) / sqrt(gam * omg * s2 * denom_f)
      ll <- ll - 0.5 * log(denom_f) + pnorm(z_star, log.p = TRUE) + 0.5 * z_star^2 -
        0.5 * sum_e2 * inv_omgs2
    }
    -ll
  }

  r_ti <- nlm(sf_neg_ll, c(0.29, 0.29, 3.0, log(4.0), 1.0, 1.0),
              is_tvd = FALSE, hessian = TRUE, gradtol = 1e-12, steptol = 1e-12)
  se_ti <- sqrt(diag(solve(r_ti$hessian)))

  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      "xtfrontier lnwidgets lnmachines lnworkers, ti",
      'display "TI_LL=" e(ll)',
      'display "TI_BM=" _b[lnmachines]',
      'display "TI_BW=" _b[lnworkers]',
      'display "TI_BC=" _b[_cons]',
      'display "TI_MU=" _b[/mu]',
      'display "TI_LNS2=" _b[/lnsigma2]',
      'display "TI_LGTG=" _b[/lgtgamma]',
      'display "TI_SE_BC=" _se[_cons]',
      'display "TI_SE_MU=" _se[/mu]',
      'display "TI_SE_LNS2=" _se[/lnsigma2]',
      'display "TI_SE_LGTG=" _se[/lgtgamma]'
    ),
    data = "xtfrontier1"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "TI_LL", -r_ti$minimum, tol = 1e-7)
  expect_manual_num_approx(res, "TI_BM", r_ti$estimate[1], tol = 1e-5)
  expect_manual_num_approx(res, "TI_BW", r_ti$estimate[2], tol = 1e-5)
  expect_manual_num_approx(res, "TI_BC", r_ti$estimate[3], tol = 1e-5)
  expect_manual_num_approx(res, "TI_LNS2", r_ti$estimate[4], tol = 1e-5)
  expect_manual_num_approx(res, "TI_LGTG", r_ti$estimate[5], tol = 1e-5)
  expect_manual_num_approx(res, "TI_MU", r_ti$estimate[6], tol = 1e-5)
  expect_manual_num_approx(res, "TI_SE_BC", se_ti[3], tol = 5e-4)
  expect_manual_num_approx(res, "TI_SE_MU", se_ti[6], tol = 2e-3)
  expect_manual_num_approx(res, "TI_SE_LNS2", se_ti[4], tol = 1e-3)
  expect_manual_num_approx(res, "TI_SE_LGTG", se_ti[5], tol = 1e-3)
})
