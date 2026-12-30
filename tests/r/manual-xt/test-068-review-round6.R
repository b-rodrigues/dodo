# Round-6 PR review regression tests for [XT].

r6_run_kv <- function(stata_code, df = NULL, data = character(), env = parent.frame()) {
  preamble <- ""
  tmp_csv <- NULL
  if (!is.null(df)) {
    tmp_csv <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp_csv), add = TRUE)
    write.csv(df, tmp_csv, row.names = FALSE, na = "")
    preamble <- sprintf(
      'import delimited using "%s", clear\n',
      normalizePath(tmp_csv, winslash = "/", mustWork = TRUE)
    )
  }
  res <- run_manual_example(paste0(preamble, stata_code), data = data, env = env)
  expect_identical(res$status, 0L, info = paste("Dodo exited non-zero:\n", res$output))
  kv_lines <- grep("^KV:[^=]+=", res$lines, value = TRUE)
  kv <- list()
  for (ln in kv_lines) {
    body <- sub("^KV:", "", ln)
    eq <- regexpr("=", body, fixed = TRUE)
    k <- substr(body, 1L, eq - 1L)
    v <- trimws(substr(body, eq + 1L, nchar(body)))
    kv[[k]] <- v
  }
  list(kv = kv, output = res$output, lines = res$lines, workdir = res$workdir)
}

r6_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r6_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
  res
}

# ===========================================================================
# 1. count_cens.rs: predict gating, NB1 pr0(), xtpoisson fe noconstant, replay
# ===========================================================================
test_that("round6: xtnbreg/xtpoisson/xttobit predict gating, pr0() formula, and replay", {
  # Reject Tobit/intreg stats after count models, and count stats after censored models
  res <- r6_run_kv(
    '
use "airacc.dta", clear
quietly xtnbreg i_cnt inprog, exposure(pmiles) re
capture noisily predict bad_pr, pr(0,2)
display "KV:nb_pr_rc=" _rc
capture noisily predict bad_e, e(0,.)
display "KV:nb_e_rc=" _rc
capture noisily predict bad_ys, ystar(0,.)
display "KV:nb_ys_rc=" _rc
capture noisily predict bad_sf, stdf
display "KV:nb_sf_rc=" _rc
capture noisily predict bad_pr0_neg, pr0(-1)
display "KV:nb_pr0_neg_rc=" _rc
capture noisily predict bad_pr0_frac, pr0(0.5)
display "KV:nb_pr0_frac_rc=" _rc
capture noisily predict bad_pr0_ord, pr0(3,1)
display "KV:nb_pr0_ord_rc=" _rc
predict p_pr0, pr0(0)
display "KV:nb_r=" %21.15g e(r)
display "KV:nb_s=" %21.15g e(s)
display "KV:nb_b0=" %21.15g _b[inprog]
display "KV:nb_bc=" %21.15g _b[_cons]
display "KV:nb_pr0_obs1=" %21.15g p_pr0[1]
display "KV:nb_inprog_obs1=" %21.15g inprog[1]
display "KV:nb_pmiles_obs1=" %21.15g pmiles[1]
display "===NB_REPLAY==="
xtnbreg
display "===NB_REPLAY_END==="

quietly xtpoisson i_cnt inprog, exposure(pmiles) re
capture noisily predict bad_pp, pr(0,2)
display "KV:po_pr_rc=" _rc
display "===PO_REPLAY==="
xtpoisson
display "===PO_REPLAY_END==="

quietly xtpoisson i_cnt inprog, exposure(pmiles) re normal intpoints(7)
display "===PON_REPLAY==="
xtpoisson
display "===PON_REPLAY_END==="

quietly xtpoisson i_cnt inprog, exposure(pmiles) fe
predict p_fe_xb, xb
display "KV:po_fe_xb1=" %21.15g p_fe_xb[1]
display "KV:po_fe_b=" %21.15g _b[inprog]
display "KV:po_fe_pm1=" %21.15g pmiles[1]
display "KV:po_fe_in1=" %21.15g inprog[1]

use "nlswork3.dta", clear
quietly xttobit ln_wage age, ul(1.9) intpoints(5)
capture noisily predict bad_nu0, nu0
display "KV:tob_nu0_rc=" _rc
capture noisily predict bad_iru0, iru0
display "KV:tob_iru0_rc=" _rc
capture noisily predict bad_pr0, pr0(0)
display "KV:tob_pr0_rc=" _rc
capture noisily predict bad_n, n
display "KV:tob_n_rc=" _rc
',
    data = c("airacc", "nlswork3")
  )

  expect_equal(as.integer(res$kv$nb_pr_rc), 198L)
  expect_equal(as.integer(res$kv$nb_e_rc), 198L)
  expect_equal(as.integer(res$kv$nb_ys_rc), 198L)
  expect_equal(as.integer(res$kv$nb_sf_rc), 198L)
  expect_equal(as.integer(res$kv$nb_pr0_neg_rc), 198L)
  expect_equal(as.integer(res$kv$nb_pr0_frac_rc), 198L)
  expect_equal(as.integer(res$kv$nb_pr0_ord_rc), 198L)
  expect_equal(as.integer(res$kv$po_pr_rc), 198L)
  expect_equal(as.integer(res$kv$tob_nu0_rc), 198L)
  expect_equal(as.integer(res$kv$tob_iru0_rc), 198L)
  expect_equal(as.integer(res$kv$tob_pr0_rc), 198L)
  expect_equal(as.integer(res$kv$tob_n_rc), 198L)

  # Stata 19 [XT] xtnbreg postestimation: pr0(0) uses NB1 with delta = s/(r-1)
  r_val <- as.numeric(res$kv$nb_r)
  s_val <- as.numeric(res$kv$nb_s)
  if (r_val > 1) {
    delta <- s_val / (r_val - 1)
    mu1 <- exp(as.numeric(res$kv$nb_b0) * as.numeric(res$kv$nb_inprog_obs1) +
      as.numeric(res$kv$nb_bc) + log(as.numeric(res$kv$nb_pmiles_obs1)))
    expected_p0 <- (1 / (1 + delta))^mu1
    expect_equal(as.numeric(res$kv$nb_pr0_obs1), expected_p0, tolerance = 1e-8)
  }

  # xtpoisson, fe has no intercept even when noconstant is omitted
  expected_fe_xb <- as.numeric(res$kv$po_fe_b) * as.numeric(res$kv$po_fe_in1) +
    log(as.numeric(res$kv$po_fe_pm1))
  expect_equal(as.numeric(res$kv$po_fe_xb1), expected_fe_xb, tolerance = 1e-8)

  nb_rep <- manual_section(res, "===NB_REPLAY===", "===NB_REPLAY_END===")
  expect_manual_output_match(nb_rep, "Number of groups")
  expect_manual_output_match(nb_rep, "/ln_r")
  expect_manual_output_match(nb_rep, "/ln_s")
  expect_manual_output_match(nb_rep, "LR test vs\\. pooled")

  po_rep <- manual_section(res, "===PO_REPLAY===", "===PO_REPLAY_END===")
  expect_manual_output_match(po_rep, "Number of groups")
  expect_manual_output_match(po_rep, "/lnalpha")
  expect_manual_output_match(po_rep, "LR test of alpha=0")

  pon_rep <- manual_section(res, "===PON_REPLAY===", "===PON_REPLAY_END===")
  expect_manual_output_match(pon_rep, "Integration method:")
  expect_manual_output_match(pon_rep, "/lnsig2u")
  expect_manual_output_match(pon_rep, "LR test of sigma_u=0")
})

# ===========================================================================
# 2. nonlinear.rs: cluster banners (xtologit, xtgee) & xtlogit, fe vce(robust)
# ===========================================================================
test_that("round6: cluster banners on xtologit, xtgee, and xtlogit fe vce(robust)", {
  set.seed(602)
  N <- 40L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    cl <- ((i - 1L) %% 10L) + 1L
    u <- rnorm(1, 0, 0.5)
    x <- rnorm(T_len)
    z <- x + u + rnorm(T_len)
    yo <- as.integer(cut(z, breaks = c(-Inf, -0.3, 0.5, Inf)))
    yb <- as.integer(z > 0)
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), cl = cl, x = x, yo = yo, yb = yb)
  }
  df <- do.call(rbind, rows)

  res <- r6_run_kv(
    '
xtset id t
quietly xtreg x yb, fe vce(robust)
display "===ORD_INIT==="
xtologit yo x, intpoints(5) vce(cluster cl) nolog
display "===ORD_END==="
display "===GEE_INIT==="
xtgee yb x, family(binomial) link(logit) corr(exchangeable) vce(cluster cl) nolog
display "===GEE_END==="
display "===GEE_REP==="
xtgee
display "===GEE_REP_END==="
display "===LFE_INIT==="
xtlogit yb x, fe vce(robust)
display "===LFE_END==="
display "KV:lfe_vce=" e(vce)
display "KV:lfe_vt=" e(vcetype)
display "KV:lfe_cv=" e(clustvar)
display "KV:lfe_nc=" e(N_clust)
display "===LFE_REP==="
xtlogit
display "===LFE_REP_END==="
',
    df = df
  )

  ord_s <- manual_section(res, "===ORD_INIT===", "===ORD_END===")
  expect_manual_output_match(ord_s, "clustering on cl")
  expect_false(any(grepl("clustering on id", ord_s$lines)))

  gee_s <- manual_section(res, "===GEE_INIT===", "===GEE_END===")
  expect_manual_output_match(gee_s, "clustering on cl")
  gee_r <- manual_section(res, "===GEE_REP===", "===GEE_REP_END===")
  expect_manual_output_match(gee_r, "clustering on cl")

  lfe_s <- manual_section(res, "===LFE_INIT===", "===LFE_END===")
  expect_manual_output_match(lfe_s, "Wald chi2\\(")
  expect_manual_output_match(lfe_s, "Log pseudolikelihood")
  expect_manual_output_match(lfe_s, "Robust")
  expect_manual_output_match(lfe_s, "clustering on id")
  expect_identical(res$kv$lfe_vce, "robust")
  expect_identical(res$kv$lfe_vt, "Robust")
  expect_identical(res$kv$lfe_cv, "id")
  expect_true(as.numeric(res$kv$lfe_nc) > 0)

  lfe_r <- manual_section(res, "===LFE_REP===", "===LFE_REP_END===")
  expect_manual_output_match(lfe_r, "Robust")
  expect_manual_output_match(lfe_r, "clustering on id")
})

# ===========================================================================
# 3. xtreg: cluster nesting, nonest & non-nested absorb() DOF, replay
# ===========================================================================
test_that("round6: xtreg nesting validation, nonest/absorb cluster DOF, and replay", {
  set.seed(603)
  N <- 30L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1)
    x <- rnorm(T_len)
    # Cluster variable intentionally crosses panels
    cvar <- ((seq_len(T_len) + i) %% 6L) + 1L
    y <- 1 + 0.8 * x + u + rnorm(T_len, 0, 0.5)
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), cvar = cvar, x = x, y = y)
  }
  df <- do.call(rbind, rows)

  r6_expect_rc("xtset id t\nxtreg y x, fe vce(cluster cvar)", df = df, expected_rc = 498L)
  r6_expect_rc("xtset id t\nxtreg y x, re vce(cluster cvar)", df = df, expected_rc = 498L)

  res <- r6_run_kv(
    '
xtset id t
xtreg y x, fe vce(cluster cvar) nonest
display "KV:fe_nonest_b=" %21.15g _b[x]
display "KV:fe_nonest_se=" %21.15g _se[x]
display "===XTREG_REP==="
xtreg
display "===XTREG_REP_END==="
xtreg y x, fe absorb(cvar) vce(robust)
display "KV:fe_abs_se=" %21.15g _se[x]
',
    df = df
  )

  # R oracle for nonest FE cluster SE: eff_k = rank(=2) + (N_g - 1)
  n <- nrow(df)
  n_g <- length(unique(df$id))
  g_cl <- length(unique(df$cvar))
  ym <- df$y - ave(df$y, df$id)
  xm <- df$x - ave(df$x, df$id)
  b <- sum(xm * ym) / sum(xm * xm)
  e <- ym - b * xm
  s_c <- tapply(xm * e, df$cvar, sum)
  bread <- 1 / sum(xm * xm)
  eff_k <- 2 + (n_g - 1)
  scale_ne <- ((n - 1) / (n - eff_k)) * (g_cl / (g_cl - 1))
  se_oracle <- sqrt(bread * sum(s_c^2) * bread * scale_ne)

  expect_equal(as.numeric(res$kv$fe_nonest_b), b, tolerance = 1e-8)
  expect_equal(as.numeric(res$kv$fe_nonest_se), se_oracle, tolerance = 1e-8)

  # Verify absorb(cvar) vce(robust) matches non-nested absorb DOF scaling
  fit_abs <- lm(y ~ x + factor(id) + factor(cvar), data = df)
  x_res <- residuals(lm(x ~ factor(id) + factor(cvar), data = df))
  e_abs <- residuals(fit_abs)
  s_i <- tapply(x_res * e_abs, df$id, sum)
  bread_a <- 1 / sum(x_res * x_res)
  eff_k_a <- 2 + (g_cl - 1)
  scale_a <- ((n - 1) / (n - eff_k_a)) * (n_g / (n_g - 1))
  se_abs_oracle <- sqrt(bread_a * sum(s_i^2) * bread_a * scale_a)
  expect_equal(as.numeric(res$kv$fe_abs_se), se_abs_oracle, tolerance = 1e-7)

  rep_s <- manual_section(res, "===XTREG_REP===", "===XTREG_REP_END===")
  expect_manual_output_match(rep_s, "Number of obs")
  expect_manual_output_match(rep_s, "R-squared:")
  expect_manual_output_match(rep_s, "sigma_u")
  expect_manual_output_match(rep_s, "sigma_e")
  expect_manual_output_match(rep_s, "rho")
})

# ===========================================================================
# 4. xtset time-grid validation & xtdata be/string handling
# ===========================================================================
test_that("round6: xtset integer/delta multiple checks and xtdata be/string handling", {
  df_frac <- data.frame(id = c(1, 1, 2, 2), t = c(1.0, 1.5, 1.0, 1.5), x = 1:4)
  r6_expect_rc("xtset id t", df = df_frac, expected_rc = 451L)

  df_off <- data.frame(id = c(1, 1, 2, 2), t = c(1990, 1993, 1990, 1992), x = 1:4)
  r6_expect_rc("xtset id t, delta(2)", df = df_off, expected_rc = 451L)

  df_ok <- data.frame(id = c(1, 1, 2, 2), t = c(1990, 1994, 1990, 1992), x = 1:4)
  res_ok <- r6_run_kv("xtset id t, delta(2)\ndisplay \"KV:gaps=\" r(gaps)", df = df_ok)
  expect_equal(as.numeric(res_ok$kv$gaps), 1)

  # xtdata, be clear drops tvar and string cols; explicit string var -> r(109)
  df_xd <- data.frame(
    id = c(1, 1, 2, 2),
    yr = c(2000, 2001, 2000, 2001),
    label = c("a", "b", "c", "d"),
    x = c(1, 3, 2, 4),
    stringsAsFactors = FALSE
  )
  r6_expect_rc("xtset id yr\nxtdata label x, be clear", df = df_xd, expected_rc = 109L)
  res_be <- r6_run_kv(
    '
xtset id yr
xtdata, be clear
capture confirm variable yr
display "KV:yr_rc=" _rc
capture confirm variable label
display "KV:lbl_rc=" _rc
confirm variable x
display "KV:x_ok=1"
',
    df = df_xd
  )
  expect_true(as.integer(res_be$kv$yr_rc) != 0L)
  expect_true(as.integer(res_be$kv$lbl_rc) != 0L)
  expect_identical(res_be$kv$x_ok, "1")
})

# ===========================================================================
# 5. xtstreg vce(robust)/vce(cluster) & infer_st_var_names
# ===========================================================================
test_that("round6: xtstreg supports vce(robust)/vce(cluster) and does not guess fail var", {
  res <- r6_run_kv(
    '
use "catheter.dta", clear
xtset patient
gen long grp = ceil(patient / 4)
gen long bad_grp = mod(_n, 3) + 1
display "===STR_ROB==="
xtstreg age female, distribution(weibull) vce(robust) nolog
display "===STR_END==="
display "KV:vce=" e(vce)
display "KV:vt=" e(vcetype)
display "KV:cv=" e(clustvar)
display "KV:nc=" e(N_clust)
display "KV:rob_se=" %21.15g _se[age]
xtstreg age female, distribution(weibull) vce(cluster patient) nolog
display "KV:clp_se=" %21.15g _se[age]
xtstreg age female, distribution(weibull) vce(cluster grp) nolog
display "KV:clg_cv=" e(clustvar)
display "KV:clg_nc=" e(N_clust)
display "KV:clg_se=" %21.15g _se[age]
capture noisily xtstreg age female, distribution(weibull) vce(cluster bad_grp) nolog
display "KV:bad_rc=" _rc
',
    data = c("catheter")
  )

  str_s <- manual_section(res, "===STR_ROB===", "===STR_END===")
  expect_manual_output_match(str_s, "Log pseudolikelihood")
  expect_manual_output_match(str_s, "Robust")
  expect_manual_output_match(str_s, "clusters in patient")
  expect_false(any(grepl("LR test vs\\.", str_s$lines)))
  expect_identical(res$kv$vce, "robust")
  expect_identical(res$kv$vt, "Robust")
  expect_identical(res$kv$cv, "patient")
  expect_equal(as.numeric(res$kv$nc), 38)
  expect_equal(as.numeric(res$kv$rob_se), as.numeric(res$kv$clp_se), tolerance = 1e-10)
  expect_identical(res$kv$clg_cv, "grp")
  expect_equal(as.numeric(res$kv$clg_nc), 10)
  expect_equal(as.integer(res$kv$bad_rc), 498L)

  # stset without failure() must NOT guess unrelated column named "fail"
  df_nf <- data.frame(
    id = rep(1:10, each = 2),
    dur = abs(rnorm(20, 5, 1)) + 1,
    fail = seq_len(20)
  )
  res_nf <- r6_run_kv(
    '
xtset id
stset dur
display "===ST_NF==="
stset
display "===ST_NF_END==="
',
    df = df_nf
  )
  nf_s <- manual_section(res_nf, "===ST_NF===", "===ST_NF_END===")
  expect_false(any(grepl("Failure event:\\s*fail", nf_s$lines)))
})

# ===========================================================================
# 6. xtvarsoc common sample, irf create estimates(), parse rc_err(198)
# ===========================================================================
test_that("round6: xtvarsoc unbalanced common sample, irf create estimates(), and parse r(198)", {
  set.seed(606)
  rows <- list()
  for (i in 1:18) {
    t_start <- if (i <= 9) 1L else 3L
    ts <- t_start:10L
    m <- length(ts)
    y1 <- cumsum(rnorm(m, 0, 0.5))
    y2 <- 0.3 * y1 + rnorm(m, 0, 0.5)
    rows[[i]] <- data.frame(id = i, t = ts, y1 = y1, y2 = y2)
  }
  df_unb <- do.call(rbind, rows)

  res_soc <- r6_run_kv(
    '
xtset id t
quietly xtvar y1 y2, lags(1)
display "===SOC==="
xtvarsoc, maxlag(2)
display "===SOC_END==="
matrix S = r(results)
display "KV:n1=" S[1,1]
display "KV:n2=" S[2,1]
',
    df = df_unb
  )
  n1 <- as.numeric(res_soc$kv$n1)
  n2 <- as.numeric(res_soc$kv$n2)
  expect_true(is.finite(n1) && n1 > 0)
  expect_equal(n1, n2, tolerance = 0)

  # irf create estimates() uses stored xtvar rather than active last_xtvar; unknown opt -> r(198)
  res_irf <- r6_run_kv(
    '
use "swedishgov.dta", clear
quietly xtvar expenditure revenues grants, lags(1)
estimates store m1
quietly xtvar expenditure revenues, lags(1)
estimates store m2
irf set mytest, replace
irf create irf1, estimates(m1) step(4)
capture noisily irf create bad1, bogusopt
display "KV:bad_irf_rc=" _rc
',
    data = c("swedishgov")
  )
  expect_equal(as.integer(res_irf$kv$bad_irf_rc), 198L)

  # Structured r(198) from IntMethod::parse, XtmlogitCov::parse, SurvDist::parse
  r6_expect_rc(
    'use "airacc.dta", clear\nxtpoisson i_cnt inprog, normal intmethod(bogus)',
    data = c("airacc"),
    expected_rc = 198L
  )
  r6_expect_rc(
    'use "catheter.dta", clear\nxtset patient\nxtstreg age female, distribution(bogus)',
    data = c("catheter"),
    expected_rc = 198L
  )
  r6_expect_rc(
    'use "wagework.dta", clear\nxtset personid year\nxtmlogit working age, covariance(bogus)',
    data = c("wagework"),
    expected_rc = 198L
  )
})
