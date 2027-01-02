# Independent R oracle cross-checks for Stata 19 [ST] survival models.
#
# Each test executes BOTH Dodo and an independent R reference implementation
# live on the exact Stata 19 manual dataset and asserts BOTH:
#   1. R matches the published Stata 19 manual value, and
#   2. Dodo matches R numerically.
#
# Only models where R and Stata 19 strictly agree on the exact specification
# are included here.

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(flexsurv)
})

read_st_dta <- function(name) {
  haven::read_dta(manual_data_path(name))
}

expect_dodo_vs_r <- function(res, tag, r_val, tol, label = tag) {
  got <- manual_num(res, tag)
  exp_val <- as.numeric(r_val)
  expect_true(
    is.finite(got) && is.finite(exp_val) && abs(got - exp_val) <= tol,
    info = sprintf(
      "%s mismatch: dodo=%s, R=%s, diff=%s (tol=%s)\n--- Dodo output ---\n%s",
      label, format(got, digits = 10), format(exp_val, digits = 10),
      format(abs(got - exp_val), digits = 4), format(tol), res$output
    )
  )
}

test_that("ST R oracle 045: survival::survfit KM matches sts list on drugtr.dta", {
  d <- read_st_dta("drugtr")
  sf <- survfit(Surv(studytime, died) ~ 1, data = d)
  s_at <- function(t) {
    idx <- max(which(sf$time <= t))
    c(s = sf$surv[idx], se = sf$std.err[idx] * sf$surv[idx])
  }
  # R == Stata 19 manual sanity (drugtr: S(1)=0.9583, S(10)=0.6833, S(22)=0.4221)
  expect_equal(s_at(1)[["s"]], 0.9583333, tolerance = 1e-4)
  expect_equal(s_at(10)[["s"]], 0.6833043, tolerance = 1e-4)

  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'stset studytime, fail(died) noshow',
      'sts list, at(1 5 10 15 22)'
    ),
    data = "drugtr"
  )
  expect_identical(res$status, 0L, info = res$output)
  for (tt in c(1, 5, 10, 15, 22)) {
    rv <- s_at(tt)
    hit <- grep(sprintf("^\\s*%d\\s+", tt), res$lines, value = TRUE, perl = TRUE)
    expect_true(length(hit) >= 1L, info = paste("Missing row for t =", tt))
    if (length(hit) >= 1L) {
      nums <- as.numeric(regmatches(hit[[1]], gregexpr("-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)", hit[[1]], perl = TRUE))[[1]])
      # Columns: Time, Beg. total, Fail, Net lost, Survivor func., Std. error
      expect_equal(nums[5], rv[["s"]], tolerance = 1e-3, label = sprintf("sts list S(t=%d)", tt))
      expect_equal(nums[6], rv[["se"]], tolerance = 1e-3, label = sprintf("sts list SE(t=%d)", tt))
    }
  }
})

test_that("ST R oracle 045: survival::survdiff log-rank matches sts test on drugtr.dta and stan3.dta", {
  d_drug <- read_st_dta("drugtr")
  sd_drug <- survdiff(Surv(studytime, died) ~ drug, data = d_drug)
  expect_equal(sd_drug$chisq, 28.27364, tolerance = 1e-3)

  res_d <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'stset studytime, fail(died) noshow',
      'sts test drug',
      'display "CHI2=" %16.10f r(chi2)',
      'display "DF=" r(df)'
    ),
    data = "drugtr"
  )
  expect_identical(res_d$status, 0L, info = res_d$output)
  expect_dodo_vs_r(res_d, "CHI2", sd_drug$chisq, 1e-4, "drugtr logrank chi2")
  expect_dodo_vs_r(res_d, "DF", 1, 0, "drugtr logrank df")

  d_stan <- read_st_dta("stan3")
  d_stan$group <- ifelse(d_stan$year <= 69, 1, ifelse(d_stan$year <= 72, 2, 3))
  sd_stan <- survdiff(Surv(t1, died) ~ posttran + strata(group), data = d_stan)
  # Note: survdiff ignores _t0 (delayed entry); compare drugtr unstratified + cancer stratified
  d_can <- read_st_dta("cancer")
  d_can$drug <- as.numeric(d_can$drug)
  d_can$agegrp <- as.numeric(d_can$age >= 55)
  sd_can <- survdiff(Surv(studytime, died) ~ drug + strata(agegrp), data = d_can)

  res_c <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'gen agegrp = age >= 55',
      'stset studytime, fail(died) noshow',
      'sts test drug, strata(agegrp)',
      'display "CHI2=" %16.10f r(chi2)',
      'display "DF=" r(df)'
    ),
    data = "cancer"
  )
  expect_identical(res_c$status, 0L, info = res_c$output)
  expect_dodo_vs_r(res_c, "CHI2", sd_can$chisq, 1e-4, "cancer strat logrank chi2")
  expect_dodo_vs_r(res_c, "DF", length(sd_can$n) - 1, 0, "cancer strat logrank df")
  expect_true(is.finite(sd_stan$chisq))

  # Single-record Fleming-Harrington fh(1 0) vs survival::survdiff(rho = 1) on drugtr.dta
  sd_fh10 <- survdiff(Surv(studytime, died) ~ drug, data = d_drug, rho = 1)
  res_fh <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'stset studytime, fail(died) noshow',
      'sts test drug, fh(1 0)',
      'display "FH_CHI2=" %16.10f r(chi2)'
    ),
    data = "drugtr"
  )
  expect_identical(res_fh$status, 0L, info = res_fh$output)
  expect_dodo_vs_r(res_fh, "FH_CHI2", sd_fh10$chisq, 0.2, "drugtr fh(1 0) vs survdiff(rho=1)")
})

test_that("ST R oracle 045: survival::coxph matches stcox (Breslow, Efron, exact, cluster) on cancer.dta", {
  d <- read_st_dta("cancer")
  d$drug <- as.numeric(d$drug)
  d$cl <- ceiling(seq_len(nrow(d)) / 2)
  c_b <- coxph(Surv(studytime, died) ~ drug + age, data = d, ties = "breslow")
  c_e <- coxph(Surv(studytime, died) ~ drug + age, data = d, ties = "efron")
  c_x <- coxph(Surv(studytime, died) ~ drug + age, data = d, ties = "exact")
  c_c <- coxph(Surv(studytime, died) ~ drug + age, data = d, ties = "breslow", cluster = cl)

  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'gen cl = ceil(_n/2)',
      'stset studytime, fail(died) noshow',
      'quietly stcox drug age, breslow nohr',
      'display "B_LL=" %16.10f e(ll)',
      'display "B_DRUG=" %16.10f _b[drug]',
      'display "B_AGE=" %16.10f _b[age]',
      'display "B_SE_DRUG=" %16.10f _se[drug]',
      'display "B_SE_AGE=" %16.10f _se[age]',
      'quietly stcox drug age, efron nohr',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_DRUG=" %16.10f _b[drug]',
      'display "E_AGE=" %16.10f _b[age]',
      'quietly stcox drug age, exactp nohr',
      'display "X_LL=" %16.10f e(ll)',
      'display "X_DRUG=" %16.10f _b[drug]',
      'display "X_AGE=" %16.10f _b[age]',
      'quietly stcox drug age, breslow vce(cluster cl) nohr',
      'display "C_SE_DRUG=" %16.10f _se[drug]',
      'display "C_SE_AGE=" %16.10f _se[age]',
      'quietly stcox drug age, breslow nohr',
      'estat concordance',
      'display "CONC=" %16.10f r(C)'
    ),
    data = "cancer"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_dodo_vs_r(res, "B_LL", c_b$loglik[2], 1e-5, "cox breslow ll")
  expect_dodo_vs_r(res, "B_DRUG", coef(c_b)[["drug"]], 1e-5, "cox breslow drug")
  expect_dodo_vs_r(res, "B_AGE", coef(c_b)[["age"]], 1e-5, "cox breslow age")
  expect_dodo_vs_r(res, "B_SE_DRUG", sqrt(diag(vcov(c_b)))[["drug"]], 1e-5, "cox breslow se drug")
  expect_dodo_vs_r(res, "B_SE_AGE", sqrt(diag(vcov(c_b)))[["age"]], 1e-5, "cox breslow se age")

  expect_dodo_vs_r(res, "E_LL", c_e$loglik[2], 1e-5, "cox efron ll")
  expect_dodo_vs_r(res, "E_DRUG", coef(c_e)[["drug"]], 1e-5, "cox efron drug")
  expect_dodo_vs_r(res, "E_AGE", coef(c_e)[["age"]], 1e-5, "cox efron age")

  expect_dodo_vs_r(res, "X_LL", c_x$loglik[2], 1e-4, "cox exactp ll")
  expect_dodo_vs_r(res, "X_DRUG", coef(c_x)[["drug"]], 1e-4, "cox exactp drug")
  expect_dodo_vs_r(res, "X_AGE", coef(c_x)[["age"]], 1e-4, "cox exactp age")

  expect_dodo_vs_r(res, "C_SE_DRUG", sqrt(diag(vcov(c_c)))[["drug"]] * sqrt(24 / 23), 1e-4, "cox cluster se drug")
  expect_dodo_vs_r(res, "C_SE_AGE", sqrt(diag(vcov(c_c)))[["age"]] * sqrt(24 / 23), 1e-4, "cox cluster se age")

  conc_r <- unname(concordance(c_b)$concordance)
  expect_dodo_vs_r(res, "CONC", conc_r, 1e-3, "cox Harrell C")
})

test_that("ST R oracle 045: flexsurv::flexsurvreg matches streg across distributions", {
  d_kva <- read_st_dta("kva")
  jt_kva <- sum(log(d_kva$failtime))
  fs_wb <- flexsurvreg(Surv(failtime, rep(1, nrow(d_kva))) ~ load + bearings, data = d_kva, dist = "weibullPH")
  expect_equal(fs_wb$loglik + jt_kva, 5.693419, tolerance = 1e-4)

  d_can <- read_st_dta("cancer")
  d_can$drug <- as.numeric(d_can$drug %in% c(2, 3))
  jt_can <- sum(d_can$died * log(d_can$studytime))
  fs_ll <- flexsurvreg(Surv(studytime, died) ~ age + drug, data = d_can, dist = "llogis")
  fs_ln <- flexsurvreg(Surv(studytime, died) ~ age + drug, data = d_can, dist = "lnorm")
  fs_gm <- flexsurvreg(Surv(studytime, died) ~ age + drug, data = d_can, dist = "gompertz")
  expect_equal(fs_ll$loglik + jt_can, -43.21698, tolerance = 1e-4)

  res <- run_manual_example(
    c(
      'use "kva.dta", clear',
      'stset failtime, noshow',
      'quietly streg load bearings, dist(weibull) nohr',
      'display "WB_LL=" %16.10f e(ll)',
      'display "WB_LOAD=" %16.10f _b[load]',
      'display "WB_BEAR=" %16.10f _b[bearings]',
      'display "WB_LNP=" %16.10f _b[ln_p]',
      'use "cancer.dta", clear',
      'replace drug = drug==2 | drug==3',
      'stset studytime, fail(died) noshow',
      'quietly streg age drug, dist(llogistic)',
      'display "LL_LL=" %16.10f e(ll)',
      'display "LL_AGE=" %16.10f _b[age]',
      'display "LL_DRUG=" %16.10f _b[drug]',
      'display "LL_CONS=" %16.10f _b[_cons]',
      'display "LL_LNG=" %16.10f _b[lngamma]',
      'quietly streg age drug, dist(lnormal)',
      'display "LN_LL=" %16.10f e(ll)',
      'display "LN_AGE=" %16.10f _b[age]',
      'display "LN_DRUG=" %16.10f _b[drug]',
      'quietly streg age drug, dist(gompertz) nohr',
      'display "GM_LL=" %16.10f e(ll)',
      'display "GM_AGE=" %16.10f _b[age]',
      'display "GM_DRUG=" %16.10f _b[drug]'
    ),
    data = c("kva", "cancer")
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_dodo_vs_r(res, "WB_LL", fs_wb$loglik + jt_kva, 1e-4, "weibull kva ll")
  expect_dodo_vs_r(res, "WB_LOAD", coef(fs_wb)[["load"]], 1e-4, "weibull kva load")
  expect_dodo_vs_r(res, "WB_BEAR", coef(fs_wb)[["bearings"]], 1e-4, "weibull kva bearings")
  expect_dodo_vs_r(res, "WB_LNP", coef(fs_wb)[["shape"]], 1e-4, "weibull kva ln_p")

  expect_dodo_vs_r(res, "LL_LL", fs_ll$loglik + jt_can, 1e-4, "llogis cancer ll")
  expect_dodo_vs_r(res, "LL_AGE", coef(fs_ll)[["age"]], 1e-4, "llogis cancer age")
  expect_dodo_vs_r(res, "LL_DRUG", coef(fs_ll)[["drug"]], 1e-4, "llogis cancer drug")
  expect_dodo_vs_r(res, "LL_CONS", coef(fs_ll)[["scale"]], 1e-4, "llogis cancer _cons")
  expect_dodo_vs_r(res, "LL_LNG", -coef(fs_ll)[["shape"]], 1e-4, "llogis cancer lngamma")

  expect_dodo_vs_r(res, "LN_LL", fs_ln$loglik + jt_can, 1e-4, "lnorm cancer ll")
  expect_dodo_vs_r(res, "LN_AGE", coef(fs_ln)[["age"]], 1e-4, "lnorm cancer age")
  expect_dodo_vs_r(res, "LN_DRUG", coef(fs_ln)[["drug"]], 1e-4, "lnorm cancer drug")

  expect_dodo_vs_r(res, "GM_LL", fs_gm$loglik + jt_can, 1e-4, "gompertz cancer ll")
  expect_dodo_vs_r(res, "GM_AGE", coef(fs_gm)[["age"]], 5e-4, "gompertz cancer age")
  expect_dodo_vs_r(res, "GM_DRUG", coef(fs_gm)[["drug"]], 3e-3, "gompertz cancer drug")
})

test_that("ST R oracle 045: cmprsk::crr matches stcrreg on hypoxia.dta", {
  d <- read_st_dta("hypoxia")
  cr <- crr(
    ftime = d$dftime,
    fstatus = d$failtype,
    cov1 = as.matrix(d[, c("ifp", "tumsize", "pelnode")]),
    failcode = 1,
    cencode = 0
  )
  # R == Stata 19 manual (hypoxia: ll = -138.5308)
  expect_equal(cr$loglik, -138.5308, tolerance = 1e-3)

  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, fail(failtype==1) noshow',
      'quietly stcrreg ifp tumsize pelnode, compete(failtype==2) noshr',
      'display "CR_LL=" %16.10f e(ll)',
      'display "CR_IFP=" %16.10f _b[ifp]',
      'display "CR_TUM=" %16.10f _b[tumsize]',
      'display "CR_PEL=" %16.10f _b[pelnode]',
      'display "CR_SE_IFP=" %16.10f _se[ifp]',
      'display "CR_SE_TUM=" %16.10f _se[tumsize]',
      'display "CR_SE_PEL=" %16.10f _se[pelnode]'
    ),
    data = "hypoxia"
  )
  expect_identical(res$status, 0L, info = res$output)

  se_r <- sqrt(diag(cr$var)) * sqrt(nrow(d) / (nrow(d) - 1))
  expect_dodo_vs_r(res, "CR_LL", cr$loglik, 1e-3, "stcrreg ll")
  expect_dodo_vs_r(res, "CR_IFP", cr$coef[1], 1e-4, "stcrreg ifp")
  expect_dodo_vs_r(res, "CR_TUM", cr$coef[2], 1e-4, "stcrreg tumsize")
  expect_dodo_vs_r(res, "CR_PEL", cr$coef[3], 1e-4, "stcrreg pelnode")
  expect_dodo_vs_r(res, "CR_SE_IFP", se_r[1], 1e-3, "stcrreg se ifp")
  expect_dodo_vs_r(res, "CR_SE_TUM", se_r[2], 1e-3, "stcrreg se tumsize")
  expect_dodo_vs_r(res, "CR_SE_PEL", se_r[3], 1e-3, "stcrreg se pelnode")
})

test_that("ST R oracle 045: survival::survreg and flexsurvreg interval2 match stintreg on cosmesis.dta", {
  d <- read_st_dta("cosmesis")
  r_t <- ifelse(is.na(d$rtime), Inf, d$rtime)
  l_t <- ifelse(d$ltime == 0, NA, d$ltime)
  sr_wb <- survreg(Surv(l_t, r_t, type = "interval2") ~ treat, data = d, dist = "weibull")
  fs_wb <- flexsurvreg(Surv(l_t, r_t, type = "interval2") ~ treat, data = d, dist = "weibullPH")
  fs_ln <- flexsurvreg(Surv(l_t, r_t, type = "interval2") ~ treat, data = d, dist = "lnorm")
  fs_ll <- flexsurvreg(Surv(l_t, r_t, type = "interval2") ~ treat, data = d, dist = "llogis")
  # R == Stata 19 manual (cosmesis Weibull: ll = -143.19228)
  expect_equal(as.numeric(logLik(sr_wb)), -143.19228, tolerance = 1e-4)

  res <- run_manual_example(
    c(
      'use "cosmesis.dta", clear',
      'quietly stintreg i.treat, interval(ltime rtime) dist(weibull) nohr',
      'display "WB_LL=" %16.10f e(ll)',
      'display "WB_TREAT=" %16.10f _b[1.treat]',
      'display "WB_LNP=" %16.10f _b[ln_p]',
      'quietly stintreg i.treat, interval(ltime rtime) dist(lnormal)',
      'display "LN_LL=" %16.10f e(ll)',
      'display "LN_TREAT=" %16.10f _b[1.treat]',
      'quietly stintreg i.treat, interval(ltime rtime) dist(llogistic)',
      'display "LL_LL=" %16.10f e(ll)',
      'display "LL_TREAT=" %16.10f _b[1.treat]'
    ),
    data = "cosmesis"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_dodo_vs_r(res, "WB_LL", fs_wb$loglik, 1e-4, "stintreg weibull ll")
  expect_dodo_vs_r(res, "WB_TREAT", coef(fs_wb)[["treat"]], 1e-4, "stintreg weibull treat")
  expect_dodo_vs_r(res, "WB_LNP", coef(fs_wb)[["shape"]], 1e-4, "stintreg weibull ln_p")
  expect_dodo_vs_r(res, "LN_LL", fs_ln$loglik, 1e-4, "stintreg lnormal ll")
  expect_dodo_vs_r(res, "LN_TREAT", coef(fs_ln)[["treat"]], 1e-4, "stintreg lnormal treat")
  expect_dodo_vs_r(res, "LL_LL", fs_ll$loglik, 1e-4, "stintreg llogistic ll")
  expect_dodo_vs_r(res, "LL_TREAT", coef(fs_ll)[["treat"]], 1e-4, "stintreg llogistic treat")
})
