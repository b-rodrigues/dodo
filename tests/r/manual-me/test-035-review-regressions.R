# PR Audit Regression Suite for Stata 19 `[ME]` Suite
#
# Covers every correctness fix from the deep line-by-line PR audit,
# cross-checked against independent R oracles (`lme4`, `nlme`, `lmerTest`,
# `statmod`, `glmmTMB`, `survival`).

suppressPackageStartupMessages({
  library(haven)
  library(lme4)
  library(nlme)
  library(lmerTest)
  library(statmod)
  library(glmmTMB)
  library(survival)
})

read_me_dta <- function(name) {
  as.data.frame(haven::read_dta(manual_data_path(name)))
}

test_that("Audit 1.4 & 1.7: sort/drop before predict and exact Binomial Anscombe residuals", {
  # 1. Exact incomplete-Beta Binomial Anscombe formula on admissions.dta
  adm <- read_me_dta("admissions")
  m_adm <- lme4::glmer(
    cbind(nadmitted, napplied - nadmitted) ~ female + (1 | department),
    data = adm, family = binomial("logit"), nAGQ = 7
  )
  p_hat <- fitted(m_adm)
  beta_23 <- beta(2/3, 2/3)
  ansc_r <- sqrt(adm$napplied) *
    (pbeta(adm$nadmitted / adm$napplied, 2/3, 2/3) - pbeta(p_hat, 2/3, 2/3)) *
    beta_23 / ((p_hat * (1 - p_hat))^(1/6))

  res_adm <- run_manual_example(
    c(
      'use "admissions.dta", clear',
      'melogit nadmitted female || department:, binomial(napplied)',
      'gsort -napplied',
      'predict ansc, anscombe',
      'predict dev, deviance',
      'display "ADM_BEGIN"',
      'list department female ansc dev, sep(0)'
    ),
    data = "admissions"
  )
  expect_identical(res_adm$status, 0L, info = res_adm$output)
  adm_sec <- manual_section(res_adm, "ADM_BEGIN")
  expect_false(any(abs(ansc_r) > 5))
  # Check rows for department `anth` (female==1 and female==0) match R incomplete-Beta Anscombe
  d1_f1 <- ansc_r[adm$department == 1 & adm$female == 1]
  d1_f0 <- ansc_r[adm$department == 1 & adm$female == 0]
  expect_manual_row_approx(adm_sec, "\\banth\\s+1\\s+", d1_f1, tol = 0.05, label = "adm anth f1 anscombe")
  expect_manual_row_approx(adm_sec, "\\banth\\s+0\\s+", d1_f0, tol = 0.05, label = "adm anth f0 anscombe")

  # 2. sort & drop before predict on mixed (pig.dta)
  res_pig <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:',
      'predict r_orig, reffects',
      'predict f_orig, fitted',
      'predict rs_orig, rstandard',
      'sort weight week',
      'predict r_sort, reffects',
      'predict f_sort, fitted',
      'predict rs_sort, rstandard',
      'gen d_r = abs(r_orig - r_sort)',
      'gen d_f = abs(f_orig - f_sort)',
      'gen d_rs = abs(rs_orig - rs_sort)',
      'drop if id > 10',
      'predict r_drop, reffects',
      'gen d_rd = abs(r_orig - r_drop)',
      'display "SORT_BEGIN"',
      'summarize d_r d_f d_rs d_rd'
    ),
    data = "pig"
  )
  expect_identical(res_pig$status, 0L, info = res_pig$output)
  s_sec <- manual_section(res_pig, "SORT_BEGIN")
  expect_manual_row_approx(s_sec, "^\\s*d_r\\s+", c(90, 0, 0, 0, 0), tol = 1e-6, label = "mixed reffects sort")
  expect_manual_row_approx(s_sec, "^\\s*d_f\\s+", c(90, 0, 0, 0, 0), tol = 1e-6, label = "mixed fitted sort")
  expect_manual_row_approx(s_sec, "^\\s*d_rs\\s+", c(90, 0, 0, 0, 0), tol = 1e-6, label = "mixed rstandard sort")
  expect_manual_row_approx(s_sec, "^\\s*d_rd\\s+", c(90, 0, 0, 0, 0), tol = 1e-6, label = "mixed reffects after drop")

  # 3. sort & drop before predict on melogit (bangladesh.dta) and crossed (fifeschool.dta)
  res_bl <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use i.urban age || district:',
      'predict u0, reffects',
      'predict a0, anscombe',
      'sort age district',
      'predict u1, reffects',
      'predict a1, anscombe',
      'gen du = abs(u0 - u1)',
      'gen da = abs(a0 - a1)',
      'drop if district > 10',
      'predict u2, reffects',
      'gen du2 = abs(u0 - u2)',
      'display "BL_BEGIN"',
      'summarize du da du2'
    ),
    data = "bangladesh"
  )
  expect_identical(res_bl$status, 0L, info = res_bl$output)
  bl_sec <- manual_section(res_bl, "BL_BEGIN")
  expect_manual_row_approx(bl_sec, "^\\s*du\\s+", c(364, 0, 0, 0, 0), tol = 1e-6, label = "melogit reffects sort")
  expect_manual_row_approx(bl_sec, "^\\s*da\\s+", c(364, 0, 0, 0, 0), tol = 1e-6, label = "melogit anscombe sort")
  expect_manual_row_approx(bl_sec, "^\\s*du2\\s+", c(364, 0, 0, 0, 0), tol = 1e-6, label = "melogit reffects drop")

  res_cr <- run_manual_example(
    c(
      'use "fifeschool.dta", clear',
      'generate byte attain_gt_6 = attain > 6',
      'melogit attain_gt_6 sex || _all:R.sid || pid:',
      'predict cs0 cp0, reffects',
      'sort attain pid sid',
      'predict cs1 cp1, reffects',
      'gen dcs = abs(cs0 - cs1)',
      'gen dcp = abs(cp0 - cp1)',
      'display "CR_BEGIN"',
      'summarize dcs dcp'
    ),
    data = "fifeschool"
  )
  expect_identical(res_cr$status, 0L, info = res_cr$output)
  cr_sec <- manual_section(res_cr, "CR_BEGIN")
  expect_manual_row_approx(cr_sec, "^\\s*dcs\\s+", c(3435, 0, 0, 0, 0), tol = 1e-6, label = "crossed sid sort")
  expect_manual_row_approx(cr_sec, "^\\s*dcp\\s+", c(3435, 0, 0, 0, 0), tol = 1e-6, label = "crossed pid sort")
})

test_that("Audit 1.1 & 1.7: GLMM marginal mu, margins, continuous dydx, multiple at(), and menl margins", {
  bd <- read_me_dta("bangladesh")
  m_bd <- lme4::glmer(c_use ~ urban + age + (1 | district), data = bd, family = binomial("logit"), nAGQ = 7)
  beta_bd <- lme4::fixef(m_bd)
  sd_u <- sqrt(as.numeric(lme4::VarCorr(m_bd)$district))
  gh <- statmod::gauss.quad.prob(15, dist = "normal")
  marg_pr <- function(eta) sum(gh$weights * plogis(eta + sd_u * gh$nodes))
  eta_bd <- model.matrix(m_bd) %*% beta_bd
  r_mean_marg <- mean(vapply(as.numeric(eta_bd), marg_pr, numeric(1)))
  r_mean_fix <- mean(plogis(as.numeric(eta_bd)))
  # Continuous derivative d(E[p])/d(age) averaged over sample
  r_dydx_age <- mean(vapply(as.numeric(eta_bd), function(e) {
    sum(gh$weights * beta_bd["age"] * dlogis(e + sd_u * gh$nodes))
  }, numeric(1)))
  # at(urban=0) and at(urban=1)
  eta_u0 <- beta_bd[1] + beta_bd["age"] * bd$age
  eta_u1 <- beta_bd[1] + beta_bd["urban"] + beta_bd["age"] * bd$age
  r_at0 <- mean(vapply(eta_u0, marg_pr, numeric(1)))
  r_at1 <- mean(vapply(eta_u1, marg_pr, numeric(1)))

  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:',
      'predict pm, mu marginal',
      'predict pf, mu fixedonly',
      'display "SUM_BEGIN"',
      'summarize pm pf',
      'display "MARG_BEGIN"',
      'margins',
      'display "DYDX_BEGIN"',
      'margins, dydx(age)',
      'display "AT_BEGIN"',
      'margins, at(urban = 0) at(urban = 1)'
    ),
    data = "bangladesh"
  )
  expect_identical(res$status, 0L, info = res$output)

  s_sec <- manual_section(res, "SUM_BEGIN", "MARG_BEGIN")
  expect_manual_row_approx(s_sec, "^\\s*pm\\s+", c(1934, r_mean_marg), tol = 5e-3, label = "marginal mu mean")
  expect_manual_row_approx(s_sec, "^\\s*pf\\s+", c(1934, r_mean_fix), tol = 5e-3, label = "fixedonly mu mean")
  # Verify marginal mu strictly differs from fixedonly mu (attenuation toward 0.5)
  expect_true(abs(r_mean_marg - r_mean_fix) > 1e-3)

  m_sec <- manual_section(res, "MARG_BEGIN", "DYDX_BEGIN")
  expect_manual_row_approx(m_sec, "_cons\\s+", r_mean_marg, tol = 5e-3, label = "melogit margins")

  d_sec <- manual_section(res, "DYDX_BEGIN", "AT_BEGIN")
  expect_manual_row_approx(d_sec, "^\\s*age\\s+", r_dydx_age, tol = 1e-3, label = "melogit continuous dydx(age)")

  a_sec <- manual_section(res, "AT_BEGIN")
  expect_manual_row_approx(a_sec, "urban=0\\s+", r_at0, tol = 5e-3, label = "melogit at(urban = 0)")
  expect_manual_row_approx(a_sec, "urban=1\\s+", r_at1, tol = 5e-3, label = "melogit at(urban = 1)")

  # menl margins should evaluate actual nonlinear mean (not 0.0!)
  res_nl <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3}))',
      'display "NLMARG_BEGIN"',
      'margins'
    ),
    data = "orange"
  )
  expect_identical(res_nl$status, 0L, info = res_nl$output)
  nlm <- manual_section(res_nl, "NLMARG_BEGIN")
  expect_manual_row_approx(nlm, "_cons\\s+", 115.8, tol = 2.0, label = "menl margins mean")
})

test_that("Audit 1.2, 1.3 & 2.4: non-zero test small, factor KR df alignment, contrast/lincom small, mle dfmethod error", {
  # 1. Non-zero hypothesis `test age = -0.5, small` on veneer.dta vs lmerTest
  ven <- read_me_dta("veneer")
  m_ven <- lmerTest::lmer(
    gcf ~ followup + base_gcf + cda + age + (1 + followup | patient) + (1 | patient:tooth),
    data = ven, REML = TRUE
  )
  s_ven <- coef(summary(m_ven, ddf = "Kenward-Roger"))
  b_age <- unname(s_ven["age", "Estimate"])
  se_age <- unname(s_ven["age", "Std. Error"])
  df_age <- unname(s_ven["age", "df"])
  f_expected <- ((b_age - (-0.5)) / se_age)^2
  p_expected <- pf(f_expected, 1, df_age, lower.tail = FALSE)

  res_t <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'mixed gcf followup base_gcf cda age || patient: followup, covariance(unstructured) || tooth:, reml nolog dfmethod(kroger)',
      'display "TEST_BEGIN"',
      'test age = -0.5, small',
      'display "LIN_BEGIN"',
      'lincom age + 0.5, small'
    ),
    data = "veneer"
  )
  expect_identical(res_t$status, 0L, info = res_t$output)
  t_sec <- manual_section(res_t, "TEST_BEGIN", "LIN_BEGIN")
  expect_manual_row_approx(t_sec, "F\\(\\s*1,\\s*[0-9.]+\\)\\s*=", f_expected, tol = 0.05, label = "test age=-0.5 small F")
  expect_manual_row_approx(t_sec, "Prob > F\\s*=", p_expected, tol = 0.02, label = "test age=-0.5 small p")

  l_sec <- manual_section(res_t, "LIN_BEGIN")
  expect_manual_row_approx(l_sec, "\\(1\\)\\s+", c(b_age + 0.5, se_age), tol = 5e-3, label = "lincom small")

  # 2. Factor-variable KR df alignment (`e(df)` dim == k_f), `contrast ..., small`, `mcompare(bonferroni)`
  res_fv <- run_manual_example(
    c(
      'use "clippings.dta", clear',
      'egen wpunit = group(nitrogen block)',
      'mixed chlorophyll i.nitrogen i.thatch i.block || wpunit:, reml nolog dfmethod(kroger)',
      'matrix D = e(df)',
      'display "DIM=" colsof(D)',
      'display "CONT_BEGIN"',
      'contrast i.nitrogen, small cieffects mcompare(bonferroni)'
    ),
    data = "clippings"
  )
  expect_identical(res_fv$status, 0L, info = res_fv$output)
  expect_manual_output_match(res_fv, "DIM=\\s*7")
  c_sec <- manual_section(res_fv, "CONT_BEGIN")
  expect_manual_output_match(c_sec, "Bonferroni")
  expect_manual_output_match(c_sec, "ddf")

  # 3. `dfmethod()` without `reml` must error with r(198)
  res_err <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'capture noisily mixed weight week || id:, dfmethod(kroger)',
      'display "RC=" _rc'
    ),
    data = "pig"
  )
  expect_manual_output_match(res_err, "RC=198")
})

test_that("Audit 1.5, 1.6 & 2.1: 3-level block-diag GLMM, unbalanced exchangeable residuals, order-insensitive _all, cov(fixed)", {
  # 1. 3-level block-diagonal GLMM must not panic on `predict re*, reffects`
  res_bd <- run_manual_example(
    c(
      'use "melanoma.dta", clear',
      'mepoisson deaths uv || nation: uv, cov(identity) || nation: || region:',
      'predict re*, reffects',
      'display "BD_OK"'
    ),
    data = "melanoma"
  )
  expect_identical(res_bd$status, 0L, info = res_bd$output)
  expect_manual_output_match(res_bd, "BD_OK")

  # 2. Unbalanced panel `residuals(exchangeable)` matches nlme::lme global correlation
  cw <- read_me_dta("childweight")
  m_cw <- nlme::lme(
    weight ~ age + girl,
    data = cw,
    random = ~ 1 | id,
    correlation = nlme::corCompSymm(form = ~ 1 | id),
    method = "REML"
  )
  r_cw_ll <- as.numeric(logLik(m_cw))
  res_cw <- run_manual_example(
    c(
      'use "childweight.dta", clear',
      'mixed weight age girl || id:, residuals(exchangeable) reml nolog'
    ),
    data = "childweight"
  )
  expect_identical(res_cw$status, 0L, info = res_cw$output)
  expect_manual_row_approx(res_cw, "Log restricted-likelihood\\s*=", r_cw_ll, tol = 0.25, label = "unbalanced exch LL")

  # 3. Order-insensitive `|| _all: R.week` vs `|| id:` on pig.dta
  res_ord <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "A_BEGIN"',
      'mixed weight week || _all: R.week || id:, nolog',
      'display "B_BEGIN"',
      'mixed weight week || id: || _all: R.week, nolog'
    ),
    data = "pig"
  )
  expect_identical(res_ord$status, 0L, info = res_ord$output)
  sec_a <- manual_section(res_ord, "A_BEGIN", "B_BEGIN")
  sec_b <- manual_section(res_ord, "B_BEGIN")
  ll_a <- as.numeric(sub(".*=", "", regmatches(sec_a$output, regexpr("Log likelihood\\s*=\\s*-?[0-9.]+", sec_a$output))))
  ll_b <- as.numeric(sub(".*=", "", regmatches(sec_b$output, regexpr("Log likelihood\\s*=\\s*-?[0-9.]+", sec_b$output))))
  expect_equal(ll_a, ll_b, tolerance = 1e-2)

  # 4. `cov(fixed(M))` in mixed keeps G = M unscaled (not multiplied by sigma_e^2)
  res_fix <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'matrix M = (16)',
      'mixed weight week || id:, cov(fixed(M)) nolog'
    ),
    data = "pig"
  )
  expect_identical(res_fix$status, 0L, info = res_fix$output)
  expect_manual_row_approx(res_fix, "var\\(_cons\\)", 16.0, tol = 1e-4, label = "cov(fixed) unscaled")
})

test_that("Audit 1.8: stratified svy: melogit (numeric & string), custom vce(cluster), svy: metobit, crossed robust error", {
  # 1. Stratified svy: melogit with string PSU & strata
  res_svy <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'gen str8 s_psu = string(district)',
      'gen str4 s_str = cond(district <= 30, "A", "B")',
      'svyset s_psu, strata(s_str)',
      'display "SVY_BEGIN"',
      'svy: melogit c_use urban age || district:',
      'display "NSTR=" e(N_strata)'
    ),
    data = "bangladesh"
  )
  expect_identical(res_svy$status, 0L, info = res_svy$output)
  expect_manual_output_match(res_svy, "Number of strata =\\s+2")
  expect_manual_output_match(res_svy, "NSTR=2")

  # 2. Custom `vce(cluster coarse_id)` strictly coarsens top RE group
  res_cl <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'gen coarse_id = ceil(district / 6)',
      'melogit c_use urban age || district:, vce(cluster coarse_id)'
    ),
    data = "bangladesh"
  )
  expect_identical(res_cl$status, 0L, info = res_cl$output)
  expect_manual_output_match(res_cl, "adjusted for 11 clusters in coarse_id")

  # 3. `svy: metobit` dispatches cleanly
  res_st <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'svyset id',
      'svy: metobit weight week || id:, ll(0)'
    ),
    data = "pig"
  )
  expect_identical(res_st$status, 0L, info = res_st$output)
  expect_manual_output_match(res_st, "Survey: Mixed-effects tobit regression")

  # 4. Crossed GLMM with `vce(robust)` returns r(498)
  res_cr <- run_manual_example(
    c(
      'use "fifeschool.dta", clear',
      'generate byte attain_gt_6 = attain > 6',
      'capture noisily melogit attain_gt_6 sex || _all:R.sid || pid:, vce(robust)',
      'display "RC=" _rc'
    ),
    data = "fifeschool"
  )
  expect_manual_output_match(res_cr, "RC=498")
})

test_that("Audit 2.2, 2.5 & 3.x: estat sd post off-diag, menl renamed params & arity, qnorm, stcurve, display flags", {
  # 1. `estat sd, post` preserves off-diagonal e(V) and syncs _b[]/lincom/test
  res_sd <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: week, cov(unstructured) nolog',
      'estat sd, post',
      'matrix Vsd = e(V)',
      'display "OFFDIAG=" Vsd[1,2]',
      'display "BSYNC=" _b[id:sd(week)]',
      'lincom _b[id:sd(week)] - _b[id:sd(_cons)]'
    ),
    data = "pig"
  )
  expect_identical(res_sd$status, 0L, info = res_sd$output)
  expect_manual_output_match(res_sd, "OFFDIAG=-?[0-9.]+")
  off_m <- regmatches(res_sd$output, regexpr("OFFDIAG=-?[0-9.eE+-]+", res_sd$output))
  off_v <- as.numeric(sub("OFFDIAG=", "", off_m))
  expect_true(is.finite(off_v) && abs(off_v) > 1e-6)

  # 2. `menl` renamed parameters on theoph.dta match standard names + arity r(102)
  res_th <- run_manual_example(
    c(
      'use "theoph.dta", clear',
      'menl conc = (dose*{rke:}*{rka:}/({rcl:}*({rka:}-{rke:})))*(exp(-{rke:}*time)-exp(-{rka:}*time)), define(rcl: exp({p0}+{W0[subject]})) define(rka: exp({p1}+{W1[subject]})) define(rke: exp({p2})) resvariance(power _yhat)',
      'display "TH_LL=" e(ll)',
      'capture noisily predict only_one, reffects',
      'display "ARITY_RC=" _rc'
    ),
    data = "theoph"
  )
  expect_identical(res_th$status, 0L, info = res_th$output)
  expect_manual_row_approx(res_th, "TH_LL=", -167.67964, tol = 0.5, label = "theoph renamed params LL")
  expect_manual_output_match(res_th, "ARITY_RC=102")

  # 3. `stcurve` requires mestreg (r(301) after mixed) and supports title()
  res_sc <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:, nolog',
      'capture noisily stcurve, survival',
      'display "SC_RC=" _rc',
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'mestreg age female || patient:, distribution(weibull)',
      'stcurve, survival title("Catheter Survival")',
      'graph export "stcurve_titled.svg", replace'
    ),
    data = c("pig", "catheter")
  )
  expect_identical(res_sc$status, 0L, info = res_sc$output)
  expect_manual_output_match(res_sc, "SC_RC=301")
  expect_manual_plot_saved(res_sc, "stcurve_titled.svg")

  # 4. Display options `nofetable`, `noretable`, `dftable(pvalue)`, `coeflegend`, `estmetric`, and `noestimate` r(198)
  res_disp <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "NOFE_BEGIN"',
      'mixed weight week || id:, nofetable nolog',
      'display "NORE_BEGIN"',
      'mixed, noretable',
      'display "LEG_BEGIN"',
      'mixed, coeflegend',
      'display "EST_BEGIN"',
      'mixed, estmetric',
      'capture noisily mixed weight week || id:, noestimate',
      'display "NOEST_RC=" _rc'
    ),
    data = "pig"
  )
  expect_identical(res_disp$status, 0L, info = res_disp$output)
  nofe <- manual_section(res_disp, "NOFE_BEGIN", "NORE_BEGIN")
  nore <- manual_section(res_disp, "NORE_BEGIN", "LEG_BEGIN")
  leg <- manual_section(res_disp, "LEG_BEGIN", "EST_BEGIN")
  expect_false(any(grepl("Coefficient\\s+Std\\. err\\.", nofe$lines)))
  expect_false(any(grepl("Random-effects parameters", nore$lines)))
  expect_true(any(grepl("Coefficient\\s+Std\\. err\\.", nore$lines)))
  expect_true(any(grepl("_b\\[", leg$lines)))
  expect_manual_output_match(res_disp, "NOEST_RC=198")

  # 5. `qnorm` reference line bounded by theoretical quantiles on heavy-tailed data
  res_qn <- run_manual_example(
    c(
      'clear',
      'set obs 20',
      'gen x = _n',
      'replace x = 1000 in 20',
      'qnorm x',
      'graph export "qnorm_heavy.svg", replace'
    )
  )
  expect_identical(res_qn$status, 0L, info = res_qn$output)
  expect_manual_plot_saved(res_qn, "qnorm_heavy.svg")
})

test_that("Audit 2.5: menl 3-way ## expansion and define() depending on tsinit() at pos==0", {
  # 3-way `##` interaction expands main, 2-way, and 3-way terms (7 non-base terms for 3 binary vars + intercept)
  res_3w <- run_manual_example(
    c(
      'clear',
      'set obs 80',
      'gen id = ceil(_n / 4)',
      'gen a = mod(_n, 2)',
      'gen b = mod(floor(_n / 2), 2)',
      'gen c = mod(floor(_n / 4), 2)',
      'gen y = 2 + 0.5*a - 0.3*b + 0.2*c + 0.4*a*b + 0.6*a*b*c + 0.05*sin(_n)',
      'menl y = {phi:}, define(phi: i.a##i.b##i.c U0[id])',
      'display "INTER3=" _b[phi:1.a#1.b#1.c]'
    )
  )
  expect_identical(res_3w$status, 0L, info = res_3w$output)
  expect_manual_row_approx(res_3w, "INTER3=", 0.6, tol = 0.25, label = "menl 3-way ## coef")

  # `define()` depending on `tsinit()`-initialized quantity at pos==0 (phenobarb-style recursive state)
  res_ts <- run_manual_example(
    c(
      'use "phenobarb.dta", clear',
      'menl conc = dose/{V:} + L.{conc:}*exp(-{Cl:}/{V:}*D.time), define(Cl: {cl:weight}*weight*exp({U1[subject]})) define(V: {v:weight}*weight*(1+{v:apgar}*1.fapgar)*exp({U2[subject]})) tsinit({conc:} = dose/{V:}) tsmissing tsorder(time)',
      'display "PH_LL=" e(ll)'
    ),
    data = "phenobarb"
  )
  expect_identical(res_ts$status, 0L, info = res_ts$output)
  expect_manual_row_approx(res_ts, "PH_LL=", -436.36896, tol = 0.5, label = "phenobarb tsinit LL")
})

test_that("Audit2 1.1: estat sd handles exchangeable, identity (q>=2), and fixed RE blocks", {
  res_ex <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'mixed c_use urban age || district: i.children, cov(exchangeable) nolog',
      'display "EX_SD"',
      'estat sd',
      'display "EX_VAR"',
      'estat sd, variance'
    ),
    data = "bangladesh"
  )
  expect_identical(res_ex$status, 0L, info = res_ex$output)
  ex_sd <- manual_section(res_ex, "EX_SD", "EX_VAR")
  expect_manual_output_match(ex_sd, "sd\\(1\\.children\\)")
  expect_manual_output_match(ex_sd, "sd\\(2\\.children\\)")
  expect_manual_output_match(ex_sd, "sd\\(3\\.children\\)")
  expect_manual_output_match(ex_sd, "sd\\(_cons\\)")
  expect_manual_output_match(ex_sd, "corr\\(1\\.children,2\\.children\\)")

  # Verify SD equals sqrt(var) for every children term (not exp(atanh(rho)))
  ex_var <- manual_section(res_ex, "EX_VAR")
  v_line <- ex_var$lines[grep("var\\(1\\.children", ex_var$lines)[1]]
  v_num <- as.numeric(strsplit(trimws(sub(".*\\|", "", v_line)), "\\s+")[[1]][1])
  expect_manual_row_approx(ex_sd, "sd\\(1\\.children\\)", sqrt(v_num), tol = 1e-4, label = "exch sd1")
  expect_manual_row_approx(ex_sd, "sd\\(2\\.children\\)", sqrt(v_num), tol = 1e-4, label = "exch sd2")
  expect_manual_row_approx(ex_sd, "sd\\(3\\.children\\)", sqrt(v_num), tol = 1e-4, label = "exch sd3")

  # Identity with q>=2 and Fixed(M)
  res_id <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp || region: hwy unemp, cov(identity) nolog',
      'display "ID_SD"',
      'estat sd',
      'use "pig.dta", clear',
      'matrix M = (16)',
      'mixed weight week || id:, cov(fixed(M)) nolog',
      'display "FIX_SD"',
      'estat sd'
    ),
    data = c("productivity", "pig")
  )
  expect_identical(res_id$status, 0L, info = res_id$output)
  id_sd <- manual_section(res_id, "ID_SD", "FIX_SD")
  expect_manual_output_match(id_sd, "sd\\(hwy unemp")
  fix_sd <- manual_section(res_id, "FIX_SD")
  expect_manual_row_approx(fix_sd, "sd\\(_cons\\)", 4.0, tol = 1e-4, label = "fixed sd(_cons)=sqrt(16)")
})

test_that("Audit2 1.2: standalone reses, combined mixed reses(), arity r(102), and bad option r(198)", {
  res_mx <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: week, cov(unstructured) nolog',
      'predict se_only*, reses',
      'predict u1 u0, reffects reses(su1 su0)',
      'gen d_se = abs(se_only1 - su1)',
      'capture noisily predict bad_u*, reffects reses(only_one)',
      'display "ARITY_RC=" _rc',
      'capture noisily predict bad_o, bogusopt',
      'display "OPT_RC=" _rc',
      'display "SUM_SE"',
      'summarize d_se'
    ),
    data = "pig"
  )
  expect_identical(res_mx$status, 0L, info = res_mx$output)
  expect_manual_output_match(res_mx, "ARITY_RC=102")
  expect_manual_output_match(res_mx, "OPT_RC=198")
  s_se <- manual_section(res_mx, "SUM_SE")
  expect_manual_row_approx(s_se, "^\\s*d_se\\s+", c(432, 0, 0, 0, 0), tol = 1e-6, label = "mixed standalone==combined reses")

  res_gl <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:, nolog',
      'predict gse, reses',
      'predict gu, reffects reses(gse2)',
      'gen dg = abs(gse - gse2)',
      'display "GL_SUM"',
      'summarize dg'
    ),
    data = "bangladesh"
  )
  expect_identical(res_gl$status, 0L, info = res_gl$output)
  expect_manual_row_approx(manual_section(res_gl, "GL_SUM"), "^\\s*dg\\s+", c(1934, 0, 0, 0, 0), tol = 1e-6, label = "glmm standalone reses")
})

test_that("Audit2 1.3: margins use_small (Satterthwaite vs KR default), multi-token outcome, space varlist, post, atmeans, menl AME", {
  res_df <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog dfmethod(satterthwaite)',
      'display "SAT_SMALL"',
      'margins, small',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog dfmethod(kroger)',
      'display "KR_NOSMALL"',
      'margins'
    ),
    data = "veneer"
  )
  expect_identical(res_df$status, 0L, info = res_df$output)
  expect_manual_output_match(manual_section(res_df, "SAT_SMALL", "KR_NOSMALL"), "P>\\|t\\|")
  expect_manual_output_match(manual_section(res_df, "KR_NOSMALL"), "P>\\|z\\|")

  res_ol <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meologit thk prethk i.cc || school:, nolog',
      'display "OUT1"',
      'margins, predict(pr outcome(1))',
      'display "OUT2"',
      'margins, predict(pr outcome(2))'
    ),
    data = "tvsfpors"
  )
  expect_identical(res_ol$status, 0L, info = res_ol$output)
  o1 <- manual_section(res_ol, "OUT1", "OUT2")
  o2 <- manual_section(res_ol, "OUT2")
  m1 <- as.numeric(strsplit(trimws(sub(".*\\|", "", o1$lines[grep("_cons", o1$lines)[1]])), "\\s+")[[1]][1])
  m2 <- as.numeric(strsplit(trimws(sub(".*\\|", "", o2$lines[grep("_cons", o2$lines)[1]])), "\\s+")[[1]][1])
  expect_true(is.finite(m1) && is.finite(m2) && abs(m1 - m2) > 0.01)

  res_sp <- run_manual_example(
    c(
      'use "clippings.dta", clear',
      'egen wpunit = group(nitrogen block)',
      'mixed chlorophyll i.nitrogen i.thatch || wpunit:, reml nolog',
      'capture noisily margins, atmeans',
      'display "ATM_RC=" _rc',
      'display "SP_MARG"',
      'margins i.thatch i.nitrogen, post',
      'display "POST_CMD=" e(cmd)'
    ),
    data = "clippings"
  )
  expect_identical(res_sp$status, 0L, info = res_sp$output)
  expect_manual_output_match(res_sp, "POST_CMD=margins")
  expect_manual_output_match(res_sp, "ATM_RC=198")
  expect_manual_output_match(manual_section(res_sp, "SP_MARG"), "Urea")

  # menl AME on orange.dta vs exact analytical derivative averaged over age_i (not at mean age!)
  or <- read_me_dta("orange")
  names(or) <- c("tree", "age", "y")
  b1 <- 191.049; b2 <- 722.556; b3 <- 344.1624
  e_i <- exp(-(or$age - b2) / b3)
  ame_exact <- mean((b1 / b3) * e_i / (1 + e_i)^2)
  e_bar <- exp(-(mean(or$age) - b2) / b3)
  atmeans_val <- (b1 / b3) * e_bar / (1 + e_bar)^2
  expect_true(abs(ame_exact - atmeans_val) > 0.02)

  res_nl <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3}))',
      'display "NL_AME"',
      'margins, dydx(age)'
    ),
    data = "orange"
  )
  expect_identical(res_nl$status, 0L, info = res_nl$output)
  expect_manual_row_approx(manual_section(res_nl, "NL_AME"), "^\\s*age\\s+", ame_exact, tol = 5e-3, label = "menl true AME")
})

test_that("Audit2 2.1-2.4 & 3.1-3.2: dftable df col, dfmethod validation, post-deletion svy, _all label, non-mutating replay, rstandard sort, unstruct cov", {
  # 2.1 & 2.4: dftable(pvalue|ci) shows df col; errors without dfmethod/reml/oim/weights; non-mutating replay
  res_dt <- run_manual_example(
    c(
      'use "t43.dta", clear',
      'mixed score i.drug || person:, reml dfmethod(repeated) stddeviations nolog',
      'display "PV_BEGIN"',
      'mixed, dftable(pvalue) noretable',
      'display "CI_BEGIN"',
      'mixed, dftable(ci) noretable',
      'display "BARE_BEGIN"',
      'mixed, level(90)',
      'capture noisily mixed score i.drug || person:, reml dftable(pvalue)',
      'display "NODF_RC=" _rc',
      'capture noisily mixed score i.drug || person:, reml dfmethod(repeated) vce(robust)',
      'display "ROBDF_RC=" _rc'
    ),
    data = "t43"
  )
  expect_identical(res_dt$status, 0L, info = res_dt$output)
  expect_manual_output_match(manual_section(res_dt, "PV_BEGIN", "CI_BEGIN"), "\\bdf\\b\\s+t\\s+P>\\|t\\|")
  expect_manual_output_match(manual_section(res_dt, "CI_BEGIN", "BARE_BEGIN"), "\\bdf\\b\\s+\\[95% conf\\. interval\\]")
  bare <- manual_section(res_dt, "BARE_BEGIN")
  expect_manual_output_match(bare, "sd\\(_cons\\)")
  expect_manual_output_match(bare, "90% conf\\. interval")
  expect_manual_output_match(res_dt, "NODF_RC=198")
  expect_manual_output_match(res_dt, "ROBDF_RC=198")

  # 2.2: svy: melogit post-deletion counts match e(N)
  res_svy <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'replace age = . if district == 1',
      'svyset district',
      'svy: melogit c_use urban age || district:',
      'display "SVY_N=" e(N) " NPSU=" e(N_psu) " DFR=" e(df_r)'
    ),
    data = "bangladesh"
  )
  expect_identical(res_svy$status, 0L, info = res_svy$output)
  expect_manual_output_match(res_svy, "NPSU=59")
  expect_manual_output_match(res_svy, "DFR=58")

  # 2.3: || id: || _all: R.week reports _all as 1 group and _all>R.week label
  res_all <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: || _all: R.week, nolog'
    ),
    data = "pig"
  )
  expect_identical(res_all$status, 0L, info = res_all$output)
  expect_manual_output_match(res_all, "_all\\s+1\\s+432\\s+432\\.0\\s+432")
  expect_manual_output_match(res_all, "^_all>R\\.week:")
  expect_false(any(grepl("id>_all", res_all$lines)))

  # 3.1: rstandard invariant to non-time sort on AR(1) residuals
  res_ar <- run_manual_example(
    c(
      'use "ovary.dta", clear',
      'mixed follicles sin1 cos1 || mare:, residuals(ar 1, t(time)) reml nolog',
      'predict rs0, rstandard',
      'sort follicles mare',
      'predict rs1, rstandard',
      'gen d_ar = abs(rs0 - rs1)',
      'display "AR_DIFF"',
      'summarize d_ar'
    ),
    data = "ovary"
  )
  expect_identical(res_ar$status, 0L, info = res_ar$output)
  expect_manual_row_approx(manual_section(res_ar, "AR_DIFF"), "^\\s*d_ar\\s+", c(308, 0, 0, 0, 0), tol = 1e-6, label = "ar1 rstandard sort")

  # 3.2: residuals(unstructured) prints off-diagonal cov(e...,e...) rows
  res_un <- run_manual_example(
    c(
      'use "childweight.dta", clear',
      'gen int occ = round(age * 4)',
      'keep if occ <= 3',
      'bysort id occ: keep if _n == 1',
      'mixed weight age girl || id:, residuals(unstructured, t(occ)) nolog'
    ),
    data = "childweight"
  )
  expect_identical(res_un$status, 0L, info = res_un$output)
  expect_manual_output_match(res_un, "cov\\(e")
})

test_that("Audit3 1.1-1.3: full companion params (nlcom/lincom/test on ancillary & RE), panic guards, q==1 exchangeable", {
  # 1.1: nlcom/lincom/test on ancillary & RE parameters
  res_st <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'mestreg age female || patient:, distribution(weibull) nolog',
      'display "NL_P"',
      'nlcom (p: exp(_b[/ln_p]))',
      'display "SE_P=" r(V)[1,1]'
    ),
    data = "catheter"
  )
  expect_identical(res_st$status, 0L, info = res_st$output)
  se_p_m <- regexpr("SE_P=([0-9.eE+-]+)", res_st$output, perl = TRUE)
  expect_true(se_p_m > 0)
  v_p <- as.numeric(sub("SE_P=", "", regmatches(res_st$output, se_p_m)))
  expect_true(is.finite(v_p) && v_p > 1e-8)

  res_nb <- run_manual_example(
    c(
      'use "ships.dta", clear',
      'menbreg accident op_75_79 co_65_69 || ship:, exposure(service) nolog',
      'nlcom (alpha: exp(_b[/lnalpha]))',
      'display "V_ALPHA=" r(V)[1,1]'
    ),
    data = "ships"
  )
  expect_identical(res_nb$status, 0L, info = res_nb$output)
  va_m <- regexpr("V_ALPHA=([0-9.eE+-]+)", res_nb$output, perl = TRUE)
  expect_true(va_m > 0)
  expect_true(as.numeric(sub("V_ALPHA=", "", regmatches(res_nb$output, va_m))) > 1e-8)

  res_ol <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meologit thk prethk i.cc || school:, nolog',
      'lincom /cut2 - /cut1',
      'display "CUT_EST=" r(estimate) " CUT_SE=" r(se)'
    ),
    data = "tvsfpors"
  )
  expect_identical(res_ol$status, 0L, info = res_ol$output)
  expect_manual_output_match(res_ol, "CUT_SE=[0-9]")

  res_t <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:, nolog',
      'test [lns1_1_1]_cons = 0',
      'display "TEST_CHI2=" r(chi2)'
    ),
    data = "pig"
  )
  expect_identical(res_t$status, 0L, info = res_t$output)
  expect_manual_output_match(res_t, "TEST_CHI2=[0-9]")

  # 1.2: panic guards return r(198)
  res_pg <- run_manual_example(
    c(
      'use "ovary.dta", clear',
      'capture noisily mixed follicles sin1 cos1 || mare:, residuals(unstructured)',
      'display "UN_RC=" _rc',
      'capture noisily mixed follicles sin1 cos1 || mare:, residuals(spexponential)',
      'display "SP_RC=" _rc',
      'capture noisily mixed follicles sin1 cos1 || mare:, noconstant',
      'display "NC_RC=" _rc'
    ),
    data = "ovary"
  )
  expect_identical(res_pg$status, 0L, info = res_pg$output)
  expect_manual_output_match(res_pg, "UN_RC=198")
  expect_manual_output_match(res_pg, "SP_RC=198")
  expect_manual_output_match(res_pg, "NC_RC=198")

  # 1.3: q==1 cov(exchangeable) reduces to independent (no phantom atr1_1_1_2)
  res_ex1 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:, cov(exchangeable) nolog',
      'display "MX_DFC=" e(df_c) " MX_K=" e(k)',
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:, cov(exchangeable) nolog',
      'display "GL_DFC=" e(df_c) " GL_K=" e(k)'
    ),
    data = c("pig", "bangladesh")
  )
  expect_identical(res_ex1$status, 0L, info = res_ex1$output)
  expect_manual_output_match(res_ex1, "MX_DFC=1 MX_K=4")
  expect_manual_output_match(res_ex1, "GL_DFC=1 GL_K=4")
  expect_false(any(grepl("atr1_1_1_2", res_ex1$lines)))
})

test_that("Audit3 1.4-1.5: weights, fweight, 2nd-eq weights, weighted margins, svy subpop/mixed, LR suppression, menl opts & predict", {
  # 1.4: aweight r(101), negative r(402), zero excluded, fweight N, vce(robust) suppresses LR test
  res_w <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'gen w = 1',
      'capture noisily mixed weight week [aw=w] || id:',
      'display "AW_RC=" _rc',
      'gen wn = -1',
      'capture noisily mixed weight week [fw=wn] || id:',
      'display "NW_RC=" _rc',
      'gen wz = cond(_n <= 9, 0, 1)',
      'mixed weight week [fw=wz] || id:, nolog',
      'display "ZW_N=" e(N)',
      'gen wf = cond(week <= 3, 2, 1)',
      'mixed weight week [fw=wf] || id:, nolog',
      'display "FW_N=" e(N)',
      'display "FW_MARG"',
      'margins',
      'mixed weight week || id:, nolog',
      'display "UW_MARG"',
      'margins',
      'display "ROB_BEGIN"',
      'mixed weight week || id:, vce(robust) nolog',
      'display "ROB_CHIC=" e(chi2_c)'
    ),
    data = "pig"
  )
  expect_identical(res_w$status, 0L, info = res_w$output)
  expect_manual_output_match(res_w, "AW_RC=101")
  expect_manual_output_match(res_w, "NW_RC=402")
  expect_manual_output_match(res_w, "ZW_N=423")
  expect_manual_output_match(res_w, "FW_N=576")
  expect_manual_output_match(res_w, "ROB_CHIC=\\.")
  rob_sec <- manual_section(res_w, "ROB_BEGIN")
  expect_false(any(grepl("LR test vs\\. linear model", rob_sec$lines)))
  fw_m <- manual_section(res_w, "FW_MARG", "UW_MARG")
  uw_m <- manual_section(res_w, "UW_MARG")
  m_fw <- as.numeric(strsplit(trimws(sub(".*\\|", "", fw_m$lines[grep("_cons", fw_m$lines)[1]])), "\\s+")[[1]][1])
  m_uw <- as.numeric(strsplit(trimws(sub(".*\\|", "", uw_m$lines[grep("_cons", uw_m$lines)[1]])), "\\s+")[[1]][1])
  expect_true(is.finite(m_fw) && is.finite(m_uw) && abs(m_fw - m_uw) > 1.0)

  # 1.4: svy subpop, svy: mixed, svy: meqrlogit
  res_sv <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'gen sub = (district <= 30)',
      'svyset district',
      'svy, subpop(sub): melogit c_use urban age || district:',
      'display "SUB_NPSU=" e(N_psu) " SUB_NSUB=" e(N_sub)',
      'svy: meqrlogit c_use urban age || district:',
      'display "QR_CMD=" e(cmd2)',
      'use "pig.dta", clear',
      'svyset id',
      'svy: mixed weight week || id:',
      'display "SVYMX_TITLE=" e(title)'
    ),
    data = c("bangladesh", "pig")
  )
  expect_identical(res_sv$status, 0L, info = res_sv$output)
  expect_manual_output_match(res_sv, "SUB_NPSU=60")
  expect_manual_output_match(res_sv, "QR_CMD=melogit")
  expect_manual_output_match(res_sv, "SVYMX_TITLE=Survey: Mixed-effects ML regression")

  # 1.5: menl rejects unknown option, nostderr doesn't flip show_variance, predict rejects cross-cmd opts
  res_mn <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'capture noisily menl circumf = {b1}/(1+exp(-(age-{b2})/{b3})), bogusopt',
      'display "MN_BAD=" _rc',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3}))',
      'display "REP_BEGIN"',
      'menl, nostderr',
      'capture noisily predict bad_sp, stdp',
      'display "MN_STDP=" _rc',
      'predict yf_fix, yhat fixedonly',
      'predict yf_cond, yhat',
      'gen dfx = abs(yf_fix - yf_cond)',
      'display "FX_SUM"',
      'summarize dfx'
    ),
    data = "orange"
  )
  expect_identical(res_mn$status, 0L, info = res_mn$output)
  expect_manual_output_match(res_mn, "MN_BAD=198")
  expect_manual_output_match(manual_section(res_mn, "REP_BEGIN", "FX_SUM"), "var\\(U1\\)")
  expect_manual_output_match(res_mn, "MN_STDP=198")
  fx_s <- manual_section(res_mn, "FX_SUM")
  expect_true(any(grepl("35", fx_s$lines)))

  res_xp <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:, nolog',
      'capture noisily predict a1, anscombe',
      'display "MX_ANSC=" _rc',
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:, nolog',
      'capture noisily predict f1, fitted',
      'display "GL_FIT=" _rc'
    ),
    data = c("pig", "bangladesh")
  )
  expect_identical(res_xp$status, 0L, info = res_xp$output)
  expect_manual_output_match(res_xp, "MX_ANSC=198")
  expect_manual_output_match(res_xp, "GL_FIT=198")
})

test_that("Audit3 2.2-2.7 & carry-over 1-9: surv_marg_median, stcurve, ordinal margins, trailing ||, metobit ll, glmm pattern, qnorm name, estat, kroger SEs, single-level meglm", {
  # 2.2-2.6 & carry-over 6, 7, 8
  res_p <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'mestreg age female || patient:, distribution(weibull) nolog',
      'predict mm, median marginal',
      'predict mf, median fixedonly',
      'gen dmed = abs(mm - mf)',
      'display "DMED_SUM"',
      'summarize dmed',
      'capture noisily stcurve, survival at(nonexistent=1)',
      'display "STC_RC=" _rc',
      'use "tvsfpors.dta", clear',
      'meologit thk prethk i.cc || school:, nolog',
      'display "ORD_M"',
      'margins',
      'capture noisily margins, predict(outcome(99))',
      'display "OUT99_RC=" _rc',
      'use "pig.dta", clear',
      'mixed weight week || id: || , reml nolog',
      'display "TRAIL_LL=" e(ll)',
      'mixed weight week || id: week || id: week, nolog',
      'display "DUP_RE"',
      'use "bangladesh.dta", clear',
      'capture noisily melogit c_use urban || district:, cov(pattern(M))',
      'display "PAT_RC=" _rc',
      'use "pig.dta", clear',
      'qnorm weight, name(qn1, replace)',
      'graph combine qn1 qn1',
      'use "nlswork.dta", clear',
      'keep if idcode <= 200',
      'metobit ln_wage union age || idcode:, ll nolog',
      'display "TOB_DONE"',
      'use "tvsfpors.dta", clear',
      'meologit thk prethk ib1.cc || school:, nolog',
      'display "IB_DYDX"',
      'margins, dydx(cc)',
      'use "ovary.dta", clear',
      'menl follicles = {phi1: U1[mare], xb} + {phi2}*sin(2*_pi*stime*{phi3}) + {phi4}*cos(2*_pi*stime*{phi3}), rescorrelation(ar 1, t(time))',
      'predict rs_ar, rstandard',
      'gen r_ar_ok = (rs_ar < .)',
      'display "MN_AR_SUM"',
      'summarize rs_ar'
    ),
    data = c("catheter", "tvsfpors", "pig", "bangladesh", "nlswork", "ovary")
  )
  expect_identical(res_p$status, 0L, info = res_p$output)
  expect_manual_output_match(res_p, "STC_RC=111")
  ord_m <- manual_section(res_p, "ORD_M")
  expect_manual_output_match(ord_m, "1\\._predict")
  expect_manual_output_match(ord_m, "4\\._predict")
  expect_manual_output_match(res_p, "OUT99_RC=303")
  expect_manual_output_match(res_p, "TRAIL_LL=-10")
  expect_manual_output_match(res_p, "PAT_RC=198")
  expect_manual_output_match(res_p, "Limits: Lower =\\s+[0-9.-]+")
  expect_manual_output_match(manual_section(res_p, "IB_DYDX", "MN_AR_SUM"), "0\\.cc")
  expect_manual_output_match(manual_section(res_p, "MN_AR_SUM"), "rs_ar\\s+308")

  # Carry-over 1, 2, 3, 4, 5, 6
  res_co <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || _all: R.week, cov(exchangeable) nolog',
      'estat recovariance',
      'estat sd',
      'estat sd, variance',
      'use "veneer.dta", clear',
      'mixed gcf followup base_gcf cda age || patient: followup, cov(un) || tooth:, reml nolog dfmethod(kroger)',
      'display "KR_VARSE=" _se[lns1_1_1:_cons]',
      'matrix T_KR = r(table)',
      'local rn_kr : rownames T_KR',
      'display "KR_RT_ROW=`rn_kr\'"',
      'display "KR_RT_SE=" T_KR[2, e(k)]',
      'display "KR_EM"',
      'mixed, estmetric',
      'use "pig.dta", clear',
      'mixed weight week || id: week, cov(exchangeable) nolog',
      'display "ICC_EX"',
      'estat icc',
      'use "ovary.dta", clear',
      'mixed follicles sin1 cos1 || mare:, residuals(exchangeable) nolog',
      'display "EX_RES"',
      'mixed follicles sin1 cos1 || mare:, residuals(ma 1, t(time)) nolog',
      'display "MA_RES"',
      'mixed follicles sin1 cos1 || mare:, residuals(toeplitz 1, t(time)) nolog',
      'display "TP_RES"',
      'use "bangladesh.dta", clear',
      'melogit c_use urban age, nolog',
      'display "SL_LL=" e(ll) " SL_SE=" _se[urban]',
      'melogit c_use urban age || district:, or nolog',
      'display "OR_EF=" r(table)[9,1] " OR_EF_RE=" r(table)[9, e(k)]'
    ),
    data = c("pig", "veneer", "ovary", "bangladesh")
  )
  expect_identical(res_co$status, 0L, info = res_co$output)
  kr_se_m <- regexpr("KR_VARSE=([0-9.eE+-]+)", res_co$output, perl = TRUE)
  expect_true(kr_se_m > 0)
  expect_true(as.numeric(sub("KR_VARSE=", "", regmatches(res_co$output, kr_se_m))) > 1e-4)
  expect_manual_output_match(res_co, "KR_RT_ROW=b se t pvalue")
  kr_rt_m <- regexpr("KR_RT_SE=([0-9.eE+-]+)", res_co$output, perl = TRUE)
  expect_true(kr_rt_m > 0)
  expect_true(as.numeric(sub("KR_RT_SE=", "", regmatches(res_co$output, kr_rt_m))) > 1e-4)
  expect_manual_output_match(manual_section(res_co, "ICC_EX", "EX_RES"), "id\\s+\\|")
  expect_manual_output_match(res_co, "rho\\s+\\|")
  expect_manual_output_match(res_co, "ma1\\s+\\|")
  expect_manual_output_match(res_co, "rho1\\s+\\|")
  sl_m <- regexpr("SL_LL=([0-9.eE+-]+)", res_co$output, perl = TRUE)
  expect_true(sl_m > 0)
  expect_true(as.numeric(sub("SL_LL=", "", regmatches(res_co$output, sl_m))) < -100)
  expect_manual_output_match(res_co, "OR_EF=1 OR_EF_RE=0")
})

test_that("Audit4 1.1-1.5 & low items: Bernoulli norm, domain checks, replay/last_me, menl cov/ar1, predict fixed/nooffset, vce/icc, contrast/pwcompare, ordinal margins, estat, svyset, fweight metobit, graph save", {
  # 1.1: Bernoulli nonzero normalization & domain checks
  res_11 <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:, nolog',
      'scalar ll1 = e(ll)',
      'predict p1, pearson',
      'predict d1, deviance',
      'predict a1, anscombe',
      'gen c2 = cond(c_use == 1, 2, 0)',
      'melogit c2 urban age || district:, nolog',
      'display "DLL=" abs(e(ll) - scalar(ll1))',
      'predict p2, pearson',
      'predict d2, deviance',
      'predict a2, anscombe',
      'gen dp = abs(p1 - p2)',
      'gen dd = abs(d1 - d2)',
      'gen da = abs(a1 - a2)',
      'summarize dp dd da',
      'gen neg_y = -1',
      'capture noisily mepoisson neg_y urban || district:',
      'display "RC_NEG=" _rc',
      'gen z_y = 0',
      'capture noisily meglm z_y urban || district:, family(gamma)',
      'display "RC_GAM=" _rc',
      'gen bad_exp = 0',
      'capture noisily mepoisson c_use urban || district:, exposure(bad_exp)',
      'display "RC_EXP=" _rc',
      'gen const_y = 1',
      'capture noisily meologit const_y urban || district:',
      'display "RC_ORD=" _rc',
      'use "admissions.dta", clear',
      'gen bad_y = napplied + 1',
      'capture noisily melogit bad_y female || department:, binomial(napplied)',
      'display "RC_BIN=" _rc'
    ),
    data = c("bangladesh", "admissions")
  )
  expect_identical(res_11$status, 0L, info = res_11$output)
  dll_m <- regexpr("DLL=([0-9.eE+-]+)", res_11$output, perl = TRUE)
  expect_true(dll_m > 0)
  expect_lt(as.numeric(sub("DLL=", "", regmatches(res_11$output, dll_m))), 1e-8)
  expect_manual_row_approx(res_11, "^\\s*dp\\s+", c(1934, 0, 0, 0, 0), tol = 1e-8, label = "bernoulli nonzero pearson")
  expect_manual_row_approx(res_11, "^\\s*dd\\s+", c(1934, 0, 0, 0, 0), tol = 1e-8, label = "bernoulli nonzero deviance")
  expect_manual_row_approx(res_11, "^\\s*da\\s+", c(1934, 0, 0, 0, 0), tol = 1e-8, label = "bernoulli nonzero anscombe")
  expect_manual_output_match(res_11, "RC_NEG=459")
  expect_manual_output_match(res_11, "RC_GAM=459")
  expect_manual_output_match(res_11, "RC_EXP=459")
  expect_manual_output_match(res_11, "RC_ORD=148")
  expect_manual_output_match(res_11, "RC_BIN=459")

  # 1.2 & 1.4 & 1.5: Replay guard, stale last_me, predict fixed/nooffset, vce/icc validation
  res_12 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id:, nolog',
      'capture noisily melogit',
      'display "RPL_ML=" _rc',
      'capture noisily mestreg',
      'display "RPL_ST=" _rc',
      'mixed',
      'capture noisily mixed weight week || id:, vce(opg)',
      'display "VCE_OPG=" _rc',
      'capture noisily mixed weight week || id:, vce(cluster)',
      'display "VCE_CL0=" _rc',
      'capture noisily mixed weight week || id:, vce(cluster id week)',
      'display "VCE_CL2=" _rc',
      'gen bad_cl = mod(_n, 2)',
      'capture noisily mixed weight week || id:, vce(cluster bad_cl)',
      'display "VCE_NEST=" _rc',
      'mixed weight week || _all: R.week, nolog',
      'capture noisily estat icc',
      'display "ICC_CR=" _rc',
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'mestreg age female || patient:, distribution(weibull) nolog',
      'regress time age',
      'capture noisily stcurve',
      'display "STALE_STC=" _rc',
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district:, nolog',
      'predict pf5, mu fixed',
      'predict pfo, mu fixedonly',
      'predict peb, mu ebmeans',
      'gen d_fix = abs(pf5 - pfo)',
      'gen d_eb = abs(pf5 - peb)',
      'summarize d_fix d_eb',
      'use "melanoma.dta", clear',
      'mepoisson deaths uv, exposure(expected) || nation:, nolog',
      'predict xb_off, xb',
      'predict xb_nooff, xb nooffset',
      'gen d_off = abs((xb_off - xb_nooff) - ln(expected))',
      'summarize d_off'
    ),
    data = c("pig", "catheter", "bangladesh", "melanoma")
  )
  expect_identical(res_12$status, 0L, info = res_12$output)
  expect_manual_output_match(res_12, "RPL_ML=301")
  expect_manual_output_match(res_12, "RPL_ST=301")
  expect_manual_output_match(res_12, "VCE_OPG=198")
  expect_manual_output_match(res_12, "VCE_CL0=198")
  expect_manual_output_match(res_12, "VCE_CL2=198")
  expect_manual_output_match(res_12, "VCE_NEST=459")
  expect_manual_output_match(res_12, "ICC_CR=321")
  expect_manual_output_match(res_12, "STALE_STC=301")
  expect_manual_row_approx(res_12, "^\\s*d_fix\\s+", c(1934, 0, 0, 0, 0), tol = 1e-8, label = "predict fixed == fixedonly")
  expect_manual_row_approx(res_12, "^\\s*d_off\\s+", c(354, 0, 0, 0, 0), tol = 1e-6, label = "predict xb nooffset")

  # 1.3 & low items: menl 1D cov(exch), cross-level cov, Ar1 group, estat opts/coeflegend, ordinal margins, pwcompare/contrast, svyset, fweight metobit, menl predict, graph save
  res_13 <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3})), covariance(U1, exchangeable)',
      'capture noisily menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3})), covariance(NOPE, identity)',
      'display "MN_NOPE=" _rc',
      'capture noisily predict p1 p2, yhat',
      'display "MN_2V=" _rc',
      'capture noisily predict (px = {nope:})',
      'display "MN_EX=" _rc',
      'use "glucose.dta", clear',
      'menl glucose = {b1} + {U1[subject]} + {U2[subject>guar]}, rescorrelation(ar 1, t(time) group(guar))',
      'display "GL_AR1_OK=1"',
      'capture noisily menl glucose = {b1} + {U1[subject]} + {U2[subject>guar]}, covariance(*, unstructured)',
      'display "MN_XLVL=" _rc',
      'menl glucose = {b1} + {U1[subject]} + {U2[subject>guar]}, covariance(*, independent)',
      'display "GL_IND_OK=1"',
      'use "tvsfpors.dta", clear',
      'meologit thk prethk i.cc || school:, nolog',
      'display "ORD_M_CC"',
      'margins i.cc',
      'display "ORD_DYDX"',
      'margins, dydx(cc)',
      'use "clippings.dta", clear',
      'egen wpunit = group(nitrogen block)',
      'mixed chlorophyll i.nitrogen i.thatch i.block || wpunit:, reml nolog dfmethod(kroger)',
      'pwcompare i.nitrogen, small',
      'display "PW_DF=" r(table_vs)[7,1]',
      'contrast r.nitrogen, small cieffects mcompare(scheffe)',
      'capture noisily estat icc, bogus',
      'display "EST_ICC_B=" _rc',
      'capture noisily estat sd, bogus',
      'display "EST_SD_B=" _rc',
      'estat sd, coeflegend',
      'use "pig.dta", clear',
      'gen int fw2 = 2',
      'metobit weight week [fw=fw2] || id:, ll(30) nolog',
      'display "FW_SUM=" (e(N_unc) + e(N_lc) + e(N_rc)) " FW_N=" e(N)',
      'qnorm weight, name(qn_save, replace)',
      'graph save qn_save "tmp_qn_save.svg", replace',
      'svyset id || _n [pw=fw2]',
      'svyset',
      'display "SVY_STG=" r(stages) " SVY_W2=" r(wvar2)'
    ),
    data = c("orange", "glucose", "tvsfpors", "clippings", "pig")
  )
  expect_identical(res_13$status, 0L, info = res_13$output)
  expect_manual_output_match(res_13, "MN_NOPE=111")
  expect_manual_output_match(res_13, "MN_2V=103")
  expect_manual_output_match(res_13, "MN_EX=111")
  expect_manual_output_match(res_13, "GL_AR1_OK=1")
  expect_manual_output_match(res_13, "MN_XLVL=198")
  expect_manual_output_match(res_13, "GL_IND_OK=1")
  expect_manual_output_match(manual_section(res_13, "ORD_M_CC", "ORD_DYDX"), "4\\._predict#")
  expect_manual_output_match(manual_section(res_13, "ORD_DYDX"), "4\\._predict#")
  pw_m <- regexpr("PW_DF=([0-9.eE+-]+)", res_13$output, perl = TRUE)
  expect_true(pw_m > 0)
  expect_true(is.finite(as.numeric(sub("PW_DF=", "", regmatches(res_13$output, pw_m)))))
  expect_manual_output_match(res_13, "EST_ICC_B=198")
  expect_manual_output_match(res_13, "EST_SD_B=198")
  expect_manual_output_match(res_13, "_b\\[wpunit:sd\\(_cons\\)\\]")
  expect_manual_output_match(res_13, "FW_SUM=864 FW_N=864")
  expect_manual_output_match(res_13, "SVY_STG=2 SVY_W2=fw2")
})

test_that("Audit5 1.1-1.5 & low 1-7: meglm defaults/gamma, mestreg predict/PH/coef, menl safety/live predict, missingness/singleton R.var, svy PSU/icc, polish", {
  # 1.1: meglm canonical link defaults, family*link/cross-cmd guards, Gamma /logs & residuals
  res_11 <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'meglm c_use urban age || district:, family(bernoulli) nolog',
      'display "DEF_LNK=" e(link)',
      'estat icc',
      'display "DEF_ICC=" r(icc2)',
      'capture noisily meglm c_use urban || district:, family(poisson) link(logit)',
      'display "BAD_FL=" _rc',
      'capture noisily melogit c_use urban || district:, family(poisson)',
      'display "BAD_XF=" _rc',
      'capture noisily melogit c_use urban || district:, reml',
      'display "BAD_REML=" _rc',
      'capture noisily mixed c_use urban || district:, or',
      'display "BAD_OR=" _rc',
      'use "pig.dta", clear',
      'meglm weight week || id:, family(gamma) nolog',
      'display "GAM_LOGS=" _b[/:logs]',
      'predict rp_g, pearson',
      'predict rd_g, deviance',
      'predict ra_g, anscombe',
      'predict mu_g, mu',
      'gen diff_p_raw = abs(rp_g - (weight - mu_g))',
      'summarize diff_p_raw rd_g ra_g',
      'summarize diff_p_raw',
      'display "DIFF_P_MEAN=" r(mean)'
    ),
    data = c("bangladesh", "pig")
  )
  expect_identical(res_11$status, 0L, info = res_11$output)
  expect_manual_output_match(res_11, "DEF_LNK=logit")
  expect_true(as.numeric(sub(".*DEF_ICC=([0-9.eE+-]+).*", "\\1", paste(res_11$output, collapse = "\n"))) > 0)
  expect_manual_output_match(res_11, "BAD_FL=198")
  expect_manual_output_match(res_11, "BAD_XF=198")
  expect_manual_output_match(res_11, "BAD_REML=198")
  expect_manual_output_match(res_11, "BAD_OR=198")
  expect_manual_output_match(res_11, "/logs")
  expect_true(is.finite(as.numeric(sub(".*GAM_LOGS=([0-9.eE+-]+).*", "\\1", paste(res_11$output, collapse = "\n")))))
  expect_true(manual_num(res_11, "DIFF_P_MEAN") > 0.1)

  # 1.2: mestreg bare predict default (= mean), PH header "Haz. ratio", AFT/nohr replay, coef option
  res_12 <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'display "PH_BEGIN"',
      'mestreg age female || patient:, distribution(weibull) nolog',
      'predict p_def',
      'predict p_mn, mean',
      'gen d_pm = abs(p_def - p_mn)',
      'display "DPM_SUM"',
      'summarize d_pm',
      'display "COEF_BEGIN"',
      'mestreg, coef',
      'display "AFT_BEGIN"',
      'mestreg age female || patient:, distribution(weibull) time nolog',
      'display "AFT_RPL_BEGIN"',
      'mestreg, level(90)'
    ),
    data = "catheter"
  )
  expect_identical(res_12$status, 0L, info = res_12$output)
  expect_manual_output_match(manual_section(res_12, "PH_BEGIN", "DPM_SUM"), "Haz\\. ratio")
  expect_manual_row_approx(manual_section(res_12, "DPM_SUM", "COEF_BEGIN"), "^\\s*d_pm\\s+", c(76, 0, 0, 0, 0), tol = 1e-8, label = "mestreg predict default == mean")
  expect_manual_output_match(manual_section(res_12, "COEF_BEGIN", "AFT_BEGIN"), "Coefficient")
  expect_manual_output_match(manual_section(res_12, "AFT_RPL_BEGIN"), "Coefficient")
  expect_false(any(grepl("Haz\\. ratio|exp\\(b\\)", manual_section(res_12, "AFT_RPL_BEGIN")$lines)))

  # 1.3 & Low 5: menl arity/unknown fn/undefined ref/cycle errors, out-of-sample fixedonly, !tsmissing lags, initial(=), cov_blocks sort
  res_13 <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'capture noisily menl circumf = exp()',
      'display "MN_0ARG=" _rc',
      'capture noisily menl circumf = no_such_fn(age)',
      'display "MN_UNKFN=" _rc',
      'capture noisily menl circumf = {missing_ref:}',
      'display "MN_UREF=" _rc',
      'capture noisily menl circumf = {a:}, define(a: {a:} + 1)',
      'display "MN_CYC=" _rc',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3})), initial(/b1=180 /b2=700 /b3=350)',
      'preserve',
      'set obs 36',
      'replace tree = 99 in 36',
      'replace age = 1000 in 36',
      'predict py_fx, yhat fixedonly',
      'predict py_eb, yhat',
      'display "OOS_FX=" py_fx[36] " OOS_EB=" py_eb[36]',
      'restore',
      'use "theoph.dta", clear',
      'replace conc = . in 3',
      'menl conc = dose/{V:} + L.{conc:}*exp(-{Cl:}/{V:}*D.time), define(Cl: {cl:weight}*weight*exp({U1[subject]})) define(V: {v:weight}*weight*exp({U2[subject]})) tsinit({conc:} = dose/{V:}) tsorder(time)',
      'predict yh_ts, yhat',
      'display "TS_R4=" yh_ts[4]',
      'use "glucose.dta", clear',
      'display "GL_ORD"',
      'menl glucose = {b1} + {U1[subject]} + {U2[subject>guar]}, covariance(U2, identity) covariance(U1, identity)'
    ),
    data = c("orange", "theoph", "glucose")
  )
  expect_identical(res_13$status, 0L, info = res_13$output)
  expect_manual_output_match(res_13, "MN_0ARG=198")
  expect_manual_output_match(res_13, "MN_UNKFN=133")
  expect_manual_output_match(res_13, "MN_UREF=111")
  expect_manual_output_match(res_13, "MN_CYC=198")
  oos_m <- regmatches(res_13$output, regexpr("OOS_FX=[^\\s]+ OOS_EB=[^\\s]+", res_13$output))
  expect_true(length(oos_m) == 1)
  expect_false(grepl("OOS_FX=\\.", oos_m))
  expect_true(grepl("OOS_EB=\\.", oos_m))
  expect_false(grepl("TS_R4=\\.", paste(res_13$output, collapse = "\n")))
  gl_ord <- manual_section(res_13, "GL_ORD")
  subj_pos <- grep("^subject$", gl_ord$lines)[1]
  guar_pos <- grep("^subject>guar$", gl_ord$lines)[1]
  expect_true(!is.na(subj_pos) && !is.na(guar_pos) && subj_pos < guar_pos)

  # 1.4: missing offset/re_terms in predict & singleton R.var cov(exchangeable)
  res_14 <- run_manual_example(
    c(
      'use "ships.dta", clear',
      'mepoisson accident op_75_79, exposure(service) || ship:, nolog',
      'preserve',
      'replace service = . in 1',
      'predict mu_off, mu fixedonly',
      'display "OFF_R1=" mu_off[1]',
      'restore',
      'use "pig.dta", clear',
      'mixed weight || id: week, nocons nolog',
      'preserve',
      'replace week = . in 1',
      'predict fit_ms, fitted',
      'display "MIX_RE_R1=" fit_ms[1]',
      'restore',
      'use "bangladesh.dta", clear',
      'melogit c_use urban || district: age, nocons nolog',
      'keep in 1/200',
      'replace age = . in 1',
      'predict mu_re_m, mu marginal',
      'display "GLMM_RE_R1=" mu_re_m[1]',
      'clear',
      'set obs 8',
      'gen id = cond(_n <= 6, 1, 2)',
      'gen rgrp = mod(_n - 1, 3) + 1',
      'replace rgrp = 1 in 7/8',
      'gen y = 1.0 + 0.5 * rgrp + 0.3 * id + 0.1 * sin(_n)',
      'mixed y || id: R.rgrp, cov(exchangeable) nolog',
      'predict f_r, fitted',
      'predict u_r*, reffects',
      'display "SGL_F=" f_r[7] " SGL_U=" u_r1[7]'
    ),
    data = c("ships", "pig", "bangladesh")
  )
  expect_identical(res_14$status, 0L, info = res_14$output)
  expect_manual_output_match(res_14, "OFF_R1=\\.")
  expect_manual_output_match(res_14, "MIX_RE_R1=\\.")
  expect_manual_output_match(res_14, "GLMM_RE_R1=\\.")
  sgl_m <- regmatches(res_14$output, regexpr("SGL_F=[^\\s]+ SGL_U=[^\\s]+", res_14$output))
  expect_true(length(sgl_m) == 1)
  expect_false(grepl("=\\.", sgl_m))

  # 1.5 & Low 1-7: svy PSU nesting, estat icc/group/wcorr, margins, coeflegend/noretable/PowerYhat, contrast df2, subpop e(N)/constraints
  res_15 <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'gen pw = 1',
      'svyset _n [pw=pw]',
      'capture noisily svy: melogit c_use urban age || district:',
      'display "SVY_NNEST=" _rc',
      'gen sub = (district <= 30)',
      'svyset district [pw=pw]',
      'svy, subpop(sub): melogit c_use urban age || district:',
      'display "SUB_N=" e(N) " SUB_NSUB=" e(N_sub) " SUB_NSUBPOP=" e(N_subpop)',
      'capture noisily meglm c_use urban || district:, family(bernoulli) constraints(99)',
      'display "CSTR_BAD=" _rc',
      'capture noisily mixed weight week || id:, residuals(ar 0)',
      'use "pig.dta", clear',
      'capture noisily mixed weight week || id:, residuals(ar 0, t(week))',
      'display "RES_AR0=" _rc',
      'capture noisily mixed weight week || id:, level(120)',
      'display "LEV_BAD=" _rc',
      'mixed weight week || id:, residuals(ar 1, t(week)) nolog',
      'capture noisily estat icc',
      'display "ICC_RES=" _rc',
      'capture noisily estat group, bogus',
      'display "GRP_OPT=" _rc',
      'capture noisily estat wcorrelation, at(bogus=1)',
      'display "WCOR_AT=" _rc',
      'estat wcorrelation, nosort list',
      'display "WCOR_OK=1"',
      'mixed weight week || id:, nolog noretable',
      'display "NORE_END"',
      'use "bangladesh.dta", clear',
      'display "LEG_GLMM"',
      'melogit c_use urban || district:, nolog coeflegend',
      'display "LEG_END"',
      'capture noisily margins, predict(ebmeans)',
      'display "MARG_EBM=" _rc',
      'use "theoph.dta", clear',
      'display "PWR_SD"',
      'menl conc = (dose*{ke:}*{ka:}/({cl:}*({ka:}-{ke:})))*(exp(-{ke:}*time)-exp(-{ka:}*time)), define(cl: exp({b0}+{U0[subject]})) define(ka: exp({b1}+{U1[subject]})) define(ke: exp({b2})) resvariance(power _yhat) stddeviations',
      'display "PWR_END"',
      'capture noisily estat icc',
      'display "ICC_MENL=" _rc',
      'use "catheter.dta", clear',
      'mestreg age female || patient:, distribution(weibull) nolog',
      'margins, predict(mean marginal)',
      'display "MG_MARG=" r(b)[1,1]',
      'margins, predict(mean fixedonly)',
      'display "MG_FIX=" r(b)[1,1]',
      'use "clippings.dta", clear',
      'egen wpunit = group(nitrogen block)',
      'mixed chlorophyll i.nitrogen i.thatch i.block || wpunit:, reml nolog dfmethod(kroger)',
      'contrast r.nitrogen, small mcompare(scheffe)',
      'display "CON_DFR=" r(df_r) " CON_DF2=" r(df2)[1,1]'
    ),
    data = c("bangladesh", "pig", "theoph", "catheter", "clippings")
  )
  expect_identical(res_15$status, 0L, info = res_15$output)
  expect_manual_output_match(res_15, "SVY_NNEST=459")
  expect_manual_output_match(res_15, "SUB_N=1934 ")
  subp_m <- regexpr("SUB_NSUB=([0-9.eE+-]+) SUB_NSUBPOP=([0-9.eE+-]+)", res_15$output, perl = TRUE)
  expect_true(subp_m > 0)
  expect_manual_output_match(res_15, "CSTR_BAD=111")
  expect_manual_output_match(res_15, "RES_AR0=198")
  expect_manual_output_match(res_15, "LEV_BAD=198")
  expect_manual_output_match(res_15, "ICC_RES=321")
  expect_manual_output_match(res_15, "GRP_OPT=198")
  expect_manual_output_match(res_15, "WCOR_AT=198")
  expect_manual_output_match(res_15, "WCOR_OK=1")
  nore_sec <- manual_section(res_15, "WCOR_OK=1", "NORE_END")
  expect_false(any(grepl("LR test vs\\. linear model", nore_sec$lines)))
  leg_sec <- manual_section(res_15, "LEG_GLMM", "LEG_END")
  expect_true(any(grepl("_b\\[lns1_1_1:_cons\\]", leg_sec$lines)))
  expect_manual_output_match(res_15, "MARG_EBM=198")
  pwr_sec <- manual_section(res_15, "PWR_SD", "PWR_END")
  expect_true(any(grepl("\\bsigma\\s+\\|", pwr_sec$lines)))
  expect_false(any(grepl("\\bsigma2\\s+\\|", pwr_sec$lines)))
  expect_manual_output_match(res_15, "ICC_MENL=321")
  expect_true(is.finite(as.numeric(sub(".*CON_DF2=([0-9.eE+-]+).*", "\\1", paste(res_15$output, collapse = "\n")))))
})

test_that("Audit6 1.1 & 1.2: 3+ level mixed residuals scoping & crossed GLMM q>=2/exchangeable/nested sublevels", {
  res_r3 <- run_manual_example(c(
    'clear',
    'set obs 64',
    'set seed 42',
    'gen school = int((_n - 1) / 8) + 1',
    'gen student = mod(int((_n - 1) / 4), 2) + 1',
    'gen time = mod(_n - 1, 4) + 1',
    'gen x = rnormal()',
    'gen u_s = 0.7 * invnorm(uniform())',
    'bysort school: replace u_s = u_s[1]',
    'gen u_st = 0.4 * invnorm(uniform())',
    'bysort school student: replace u_st = u_st[1]',
    'gen y = 1 + 0.5 * x + u_s + u_st + 0.3 * sin(time) + 0.3 * rnormal()',
    'mixed y x || school: || student:, residuals(ar 1, t(time)) nolog',
    'di "AR_N=" e(N) " AR_CONV=" e(converged)',
    'mixed y x || school: || student:, residuals(unstructured, t(time)) nolog',
    'di "UN_N=" e(N) " UN_CONV=" e(converged)',
    'mixed y x || school: || student:, residuals(exchangeable) nolog',
    'di "EX_N=" e(N) " EX_CONV=" e(converged)',
    'estat wcorrelation, at(school=1)',
    'matrix W1 = r(Cov)',
    'di "W12_VS_W15=" (W1[1,2] - W1[1,5])',
    'gen dup_t = cond(_n <= 2, 1, time)',
    'capture noisily mixed y x || school: || student:, residuals(ar 1, t(dup_t)) nolog',
    'di "DUP_RC=" _rc'
  ))
  expect_identical(res_r3$status, 0L, info = res_r3$output)
  expect_manual_output_match(res_r3, "AR_N=64 AR_CONV=1")
  expect_manual_output_match(res_r3, "UN_N=64 UN_CONV=1")
  expect_manual_output_match(res_r3, "EX_N=64 EX_CONV=1")
  wdiff <- as.numeric(sub(".*W12_VS_W15=([-0-9.eE+-]+).*", "\\1", paste(res_r3$output, collapse = "\n")))
  expect_true(is.finite(wdiff) && abs(wdiff) > 1e-4)
  expect_manual_output_match(res_r3, "DUP_RC=459")

  res_cglmm <- run_manual_example(c(
    'clear',
    'set obs 480',
    'set seed 101',
    'gen sid = mod(_n - 1, 12) + 1',
    'gen school = int((_n - 1) / 40) + 1',
    'gen class = mod(int((_n - 1) / 20), 2) + 1',
    'gen x = rnormal()',
    'gen u_sid = 0.9 * sin(sid * 1.7)',
    'gen u_sc0 = 1.1 * cos(school * 2.1)',
    'gen u_sc1 = 0.9 * sin(school * 2.1)',
    'gen u_cl = 1.0 * cos(school * 5 + class * 2)',
    'gen eta = -0.2 + 0.8 * x + u_sid + u_sc0 + u_sc1 * x + u_cl',
    'gen y = runiform() < (1 / (1 + exp(-eta)))',
    'melogit y x || _all: R.sid || school: x, covariance(unstructured) intmethod(laplace) nolog',
    'matrix Vq = e(V)',
    'di "Q2_LNS1=" _b[/var(x[school])] " Q2_SE_ATR=" sqrt(Vq[6,6])',
    'predict cre*, reffects',
    'summarize cre1 cre2 cre3',
    'melogit y x || _all: R.sid, covariance(exchangeable) intmethod(laplace) nolog',
    'di "EXR_CONV=" e(converged) " EXR_ATR=" _b[/cov(R.sid)]',
    'melogit y x || _all: R.sid || school: || class:, intmethod(laplace) nolog',
    'matrix Ng = e(N_g)',
    'di "NG_CL=" Ng[1,3]',
    'predict u_s u_c u_r, reffects',
    'sum u_c if school == 1 & class == 1',
    'local m1 = r(mean)',
    'sum u_c if school == 2 & class == 1',
    'local m2 = r(mean)',
    'di "DIFF_SUB=" abs(`m1\' - `m2\')'
  ))
  expect_identical(res_cglmm$status, 0L, info = res_cglmm$output)
  q2_se <- as.numeric(sub(".*Q2_SE_ATR=([0-9.eE+-]+).*", "\\1", paste(res_cglmm$output, collapse = "\n")))
  expect_true(is.finite(q2_se) && q2_se > 1e-4)
  expect_manual_output_match(res_cglmm, "EXR_CONV=1")
  expect_manual_output_match(res_cglmm, "NG_CL=24")
  dsub <- as.numeric(sub(".*DIFF_SUB=([0-9.eE+-]+).*", "\\1", paste(res_cglmm$output, collapse = "\n")))
  expect_true(is.finite(dsub) && dsub > 1e-4)
})

test_that("Audit6 1.3 & 1.4: menl sci notation/logic/multi-predict and GLMM residuals/ordinal/guards", {
  res_mn <- run_manual_example(c(
    'clear',
    'set obs 40',
    'set seed 77',
    'gen id = int((_n - 1) / 4) + 1',
    'gen x = _n - 1',
    'gen flag0 = (x > 5 & x < 20) | !(x != 0)',
    'gen y = 1.5 + (2.0 + 1.5e-3 * x) + 0.5 * flag0 + 0.2 * sin(id) + 0.05 * rnormal()',
    'menl y = {phi1:} + 1.5e-3 * x + {b2} * {ispos:}, define(phi1: {b1} + {U[id]}) define(ispos: cond(x > 5 & x < 20 | !(x != 0), 1, 0)) define(c0: 0) initial(b1 1.5 b2 0.5) nolog',
    'di "MENL_CONV=" e(converged) " MENL_N=" e(N)',
    'predict double (p1 = {phi1:}) (p2 = {ispos:}), fixedonly',
    'predict p1_s, yhat',
    'predict p1_fo, yhat fixedonly',
    'capture noisily predict (pbad = {phi1:}), bogusopt',
    'di "MP_BAD=" _rc',
    'di "P2_CHECK=" (p2[1] == 1 & p2[7] == 1 & p2[2] == 0)',
    'describe p1 p2'
  ))
  expect_identical(res_mn$status, 0L, info = res_mn$output)
  expect_manual_output_match(res_mn, "MENL_CONV=1 MENL_N=40")
  expect_manual_output_match(res_mn, "MP_BAD=198")
  expect_manual_output_match(res_mn, "P2_CHECK=1")
  expect_true(any(grepl("\\bp1\\s+double", res_mn$output)))

  res_g14 <- run_manual_example(c(
    'clear',
    'set obs 80',
    'set seed 99',
    'gen id = int((_n - 1) / 4) + 1',
    'gen x = rnormal()',
    'gen xb = 0.5 + 0.6 * x + 0.4 * sin(id)',
    'gen y_nb = rpoisson(exp(xb))',
    'menbreg y_nb x || id:, nolog',
    'predict nb_mu, mu',
    'predict nb_p, pearson',
    'predict nb_d, deviance',
    'predict nb_a, anscombe',
    'gen nb_raw = y_nb - nb_mu',
    'gen diff_p = abs(nb_p - nb_raw)',
    'gen diff_d = abs(nb_d - nb_raw)',
    'gen diff_a = abs(nb_a - nb_raw)',
    'sum diff_p',
    'di "DP_MAX=" r(max)',
    'sum diff_d',
    'di "DD_MAX=" r(max)',
    'sum diff_a',
    'di "DA_MAX=" r(max)',
    'capture noisily predict nb_pm, pearson marginal',
    'di "NB_PM=" _rc',
    'capture noisily predict nb_pr, pr',
    'di "NB_PR=" _rc',
    'gen yg = 1 + 0.7 * x + 0.3 * sin(id) + 0.4 * rnormal()',
    'meglm yg x || id:, family(gaussian) nolog',
    'predict double rg, residuals',
    'predict double mg, mu',
    'gen double dg = abs(rg - (yg - mg))',
    'sum dg',
    'di "GAU_RES_ERR=" r(max)',
    'gen yord = cond(xb < -0.2, 1, cond(xb < 0.7, 2, 3))',
    'meologit yord x || id:, nolog',
    'predict p1_def',
    'predict p1_exp, pr outcome(#1)',
    'gen dord = abs(p1_def - p1_exp)',
    'sum dord',
    'di "ORD_DEF_DIFF=" r(max)',
    'capture noisily predict o_mu, mu',
    'di "ORD_MU=" _rc',
    'capture noisily predict o_p, pearson',
    'di "ORD_P=" _rc',
    'gen yb = y_nb > 0',
    'melogit yb x || id:, nolog',
    'capture noisily predict bl_s, survival',
    'di "BL_SURV=" _rc',
    'capture noisily predict bl_i, pr(0,1)',
    'di "BL_INT=" _rc',
    'capture noisily predict bl_2, pearson deviance',
    'di "BL_TWO=" _rc',
    'capture noisily predict bl_r, residuals',
    'di "BL_RES=" _rc',
    'capture noisily predict bl_rel, xb relevel(id)',
    'di "BL_REL=" _rc',
    'capture noisily predict bl_out, xb outcome(#1)',
    'di "BL_OUT=" _rc',
    'capture noisily margins, predict(residuals)',
    'di "MRG_RES=" _rc',
    'capture noisily margins, predict(bogus)',
    'di "MRG_BOG=" _rc'
  ))
  expect_identical(res_g14$status, 0L, info = res_g14$output)
  expect_true(as.numeric(sub(".*DP_MAX=([0-9.eE+-]+).*", "\\1", paste(res_g14$output, collapse = "\n"))) > 1e-3)
  expect_true(as.numeric(sub(".*DD_MAX=([0-9.eE+-]+).*", "\\1", paste(res_g14$output, collapse = "\n"))) > 1e-3)
  expect_true(as.numeric(sub(".*DA_MAX=([0-9.eE+-]+).*", "\\1", paste(res_g14$output, collapse = "\n"))) > 1e-3)
  expect_manual_output_match(res_g14, "NB_PM=198")
  expect_manual_output_match(res_g14, "NB_PR=198")
  expect_true(as.numeric(sub(".*GAU_RES_ERR=([0-9.eE+-]+).*", "\\1", paste(res_g14$output, collapse = "\n"))) < 1e-8)
  expect_true(as.numeric(sub(".*ORD_DEF_DIFF=([0-9.eE+-]+).*", "\\1", paste(res_g14$output, collapse = "\n"))) < 1e-10)
  expect_manual_output_match(res_g14, "ORD_MU=198")
  expect_manual_output_match(res_g14, "ORD_P=198")
  expect_manual_output_match(res_g14, "BL_SURV=198")
  expect_manual_output_match(res_g14, "BL_INT=198")
  expect_manual_output_match(res_g14, "BL_TWO=198")
  expect_manual_output_match(res_g14, "BL_RES=198")
  expect_manual_output_match(res_g14, "BL_REL=198")
  expect_manual_output_match(res_g14, "BL_OUT=198")
  expect_manual_output_match(res_g14, "MRG_RES=198")
  expect_manual_output_match(res_g14, "MRG_BOG=198")
})

test_that("Audit6 1.5 & Low 1-5: mestreg time/tratio, mixed offset/dup/pattern/small, estat, margins, menl initial/tsinit", {
  res_surv <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'capture noisily mestreg age female || patient:, nolog',
      'di "NO_DIST=" _rc',
      'capture noisily mestreg age female || patient:, distribution(weibull) tratio nolog',
      'di "PH_TR=" _rc',
      'capture noisily mestreg age female || patient:, distribution(weibull) time hr nolog',
      'di "AFT_HR=" _rc',
      'mestreg age female || patient:, distribution(weibull) time tratio nolog',
      'mestreg age female || patient:, distribution(gamma) nolog',
      'capture noisily mestreg, hr',
      'di "GAM_RHR=" _rc'
    ),
    data = "catheter"
  )
  expect_identical(res_surv$status, 0L, info = res_surv$output)
  expect_manual_output_match(res_surv, "NO_DIST=198")
  expect_manual_output_match(res_surv, "PH_TR=198")
  expect_manual_output_match(res_surv, "AFT_HR=198")
  expect_true(any(grepl("Time ratio", res_surv$output)))
  expect_manual_output_match(res_surv, "GAM_RHR=198")

  res_mxd <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'capture noisily mixed weight week || id:, offset(week) nolog',
      'di "MX_OFF=" _rc',
      'capture noisily mixed weight week || id:, exp(week) nolog',
      'di "MX_EXP=" _rc',
      'capture noisily mixed weight week || id:, small nolog',
      'di "MX_SM=" _rc',
      'capture noisily mixed weight week || id:, intmethod(laplace) nolog',
      'di "MX_INTM=" _rc',
      'capture noisily mixed weight week || id:, intpoints(5) nolog',
      'di "MX_INTP=" _rc',
      'capture noisily mixed weight week || id:, reffects nolog',
      'di "MX_REFF=" _rc',
      'mixed weight week || id: || id:, nolog',
      'di "DUP_ID_N=" e(N)',
      'matrix badF = (1, 0, 0 \\ 0, 1, 0 \\ 0, 0, 1)',
      'capture noisily mixed weight week || id: week, cov(fixed(badF)) nolog',
      'di "BAD_DIM=" _rc',
      'matrix patEq = (1, 0 \\ 0, 1)',
      'mixed weight week || id: week, cov(pattern(patEq)) nolog',
      'estat sd',
      'matrix Vsd = r(V)',
      'di "PAT_SD1_SE=" sqrt(Vsd[1,1]) " PAT_SD2_SE=" sqrt(Vsd[2,2])',
      'estat sd, variance',
      'capture noisily test week = 0, small',
      'di "T_NOSM=" _rc',
      'capture noisily lincom week, small',
      'di "L_NOSM=" _rc',
      'capture noisily margins, small',
      'di "M_NOSM=" _rc',
      'gen grp2 = mod(id, 2)',
      'gen grp3 = mod(id, 3)',
      'mixed weight i.grp2 i.grp3 || id:, nolog',
      'capture noisily contrast i.grp2, small',
      'di "C_NOSM=" _rc',
      'capture noisily pwcompare grp2, small',
      'di "P_NOSM=" _rc',
      'estat wcorrelation',
      'matrix rG = r(G)',
      'di "RG_DIM=" rowsof(rG) "x" colsof(rG)',
      'capture noisily estat df, method(kroger)',
      'di "DF_NOML=" _rc',
      'margins i.grp2 i.grp3, post',
      'matrix Bdis = e(b)',
      'di "B_DIS_NC=" colsof(Bdis) " B_0G2=" _b[0.grp2] " B_0G3=" _b[0.grp3]',
      'capture noisily mixed weight week || id:, reml vce(robust) nolog',
      'di "REML_ROB=" _rc',
      'mixed weight week || id:, vce(robust) nolog',
      'capture noisily estat df, method(kroger)',
      'di "DF_ROB=" _rc',
      'gen y_cnt = round(weight)',
      'gen exp_v = 1 + week',
      'mepoisson y_cnt week, exposure(exp_v) || id:, nolog',
      'margins, predict(mu)',
      'matrix Mo1 = r(b)',
      'margins, predict(nooffset)',
      'matrix Mo2 = r(b)',
      'di "NOOFF_DIFF=" abs(Mo1[1,1] - Mo2[1,1])',
      'gen yc = cond(weight < 25, 25, weight)',
      'capture noisily metobit yc week || id:, ll(30) ul(20) nolog',
      'di "TB_BAD=" _rc',
      'gen yl = weight',
      'gen yu = weight',
      'replace yl = weight + 5 in 1',
      'capture noisily meintreg yl yu week || id:, nolog',
      'di "IR_BAD=" _rc'
    ),
    data = "pig"
  )
  expect_identical(res_mxd$status, 0L, info = res_mxd$output)
  expect_manual_output_match(res_mxd, "MX_OFF=198")
  expect_manual_output_match(res_mxd, "MX_EXP=198")
  expect_manual_output_match(res_mxd, "MX_SM=198")
  expect_manual_output_match(res_mxd, "MX_INTM=198")
  expect_manual_output_match(res_mxd, "MX_INTP=198")
  expect_manual_output_match(res_mxd, "MX_REFF=198")
  expect_manual_output_match(res_mxd, "DUP_ID_N=432")
  expect_manual_output_match(res_mxd, "BAD_DIM=503")
  sd1_se <- as.numeric(sub(".*PAT_SD1_SE=([0-9.eE+-]+) PAT_SD2_SE=([0-9.eE+-]+).*", "\\1", paste(res_mxd$output, collapse = "\n")))
  sd2_se <- as.numeric(sub(".*PAT_SD1_SE=([0-9.eE+-]+) PAT_SD2_SE=([0-9.eE+-]+).*", "\\2", paste(res_mxd$output, collapse = "\n")))
  expect_true(is.finite(sd1_se) && sd1_se > 1e-4)
  expect_true(abs(sd1_se - sd2_se) < 1e-10)
  expect_manual_output_match(res_mxd, "T_NOSM=198")
  expect_manual_output_match(res_mxd, "L_NOSM=198")
  expect_manual_output_match(res_mxd, "M_NOSM=198")
  expect_manual_output_match(res_mxd, "C_NOSM=198")
  expect_manual_output_match(res_mxd, "P_NOSM=198")
  expect_manual_output_match(res_mxd, "B_DIS_NC=5")
  expect_true(as.numeric(sub(".*NOOFF_DIFF=([0-9.eE+-]+).*", "\\1", paste(res_mxd$output, collapse = "\n"))) > 1e-3)
  expect_manual_output_match(res_mxd, "RG_DIM=1x1")
  expect_manual_output_match(res_mxd, "DF_NOML=321")
  expect_manual_output_match(res_mxd, "REML_ROB=198")
  expect_manual_output_match(res_mxd, "DF_ROB=321")
  expect_manual_output_match(res_mxd, "TB_BAD=198")
  expect_manual_output_match(res_mxd, "IR_BAD=459")

  res_prod <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp || region: emp, noconstant || region: || state:, nolog',
      'estat icc',
      'di "ICC_NLVL=" (r(icc3) != .) " DUP_ONLY2=" (r(icc4) == .)',
      'estat recovariance',
      'matrix C3 = r(Cov3)',
      'matrix C2 = r(Cov2)',
      'di "REC_DIMS=" rowsof(C3) "x" colsof(C3) "_" rowsof(C2) "x" colsof(C2)',
      'mixed gsp private emp || region: emp, noconstant || state:, nolog',
      'capture noisily estat icc',
      'di "ICC_NC=" _rc'
    ),
    data = "productivity"
  )
  expect_identical(res_prod$status, 0L, info = res_prod$output)
  expect_manual_output_match(res_prod, "ICC_NLVL=1 DUP_ONLY2=1")
  expect_manual_output_match(res_prod, "REC_DIMS=2x2_1x1")
  expect_manual_output_match(res_prod, "ICC_NC=321")

  res_ven <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'mixed gcf followup base_gcf cda age || patient: || tooth:, reml dfmethod(kroger) nolog',
      'capture noisily estat df, eim oim',
      'di "DF_BOTH=" _rc',
      'estat df, method(kroger) eim',
      'matrix DF_E = r(df)',
      'estat df, method(kroger) oim',
      'matrix DF_O = r(df)',
      'di "DF_EIM1=" DF_E[1,1] " DF_OIM1=" DF_O[1,1]'
    ),
    data = "veneer"
  )
  expect_identical(res_ven$status, 0L, info = res_ven$output)
  expect_manual_output_match(res_ven, "DF_BOTH=198")
  expect_true(grepl("DF_EIM1=[0-9.]+ DF_OIM1=[0-9.]+", paste(res_ven$output, collapse = "\n")))

  res_mn2 <- run_manual_example(c(
    'clear',
    'set obs 40',
    'set seed 55',
    'gen id = int((_n - 1) / 4) + 1',
    'gen t = mod(_n - 1, 4) + 1',
    'tsset id t',
    'gen x = rnormal()',
    'gen y = 1.0 + 0.4 * x + 0.2 * sin(id) + 0.05 * rnormal()',
    'capture noisily menl y = {b0} + {b1} * x, initial(bogus 1.0)',
    'di "INIT_BAD=" _rc',
    'menl y = {b0} + {b1} * L.{s:}, tsinit({s:} = 1.0) tsmissing nolog',
    'di "TSINIT_OK=" e(converged)',
    'menl y = {phi1: x _cons} + {phi2: x} + {U[id]}, initial(phi1:x 0.3 phi2:x 0.1) nolog',
    'di "FIRST_EQ_DIFF=" abs(_b[x] - _b[phi1:x])'
  ))
  expect_identical(res_mn2$status, 0L, info = res_mn2$output)
  expect_manual_output_match(res_mn2, "INIT_BAD=111")
  expect_manual_output_match(res_mn2, "TSINIT_OK=1")
  expect_true(as.numeric(sub(".*FIRST_EQ_DIFF=([0-9.eE+-]+).*", "\\1", paste(res_mn2$output, collapse = "\n"))) < 1e-12)
})

test_that("Audit7: Laplace grid/ebmeans, Gamma logs, multistage svy, 3-level mixed weights, anova vs repeated DF, ignored opts, Gaussian log nd2, menl initial/if/define/tsset, rstandard _all, estat icc/sd, graph save", {
  # High 1: 12-study Laplace meglm (no 5^12 OOM), predict defaults to ebmodes, explicit ebmeans rejected
  res_h1 <- run_manual_example(c(
    'clear',
    'set obs 12',
    'gen study = _n',
    'gen y = rnormal(0, 1)',
    'matrix f = J(12, 12, 0)',
    'forvalues i = 1/12 {',
    '  matrix f[`i\', `i\'] = 0.25',
    '}',
    'meglm y || _all: ibn.study, nocons cov(fixed(f)) intm(laplace) nocnsreport nolog',
    'di "LAP_CONV=" e(converged)',
    'predict u1 u2 u3 u4 u5 u6 u7 u8 u9 u10 u11 u12, reffects',
    'count if !missing(u1)',
    'di "LAP_U_N=" r(N)',
    'capture noisily predict ue1 ue2 ue3 ue4 ue5 ue6 ue7 ue8 ue9 ue10 ue11 ue12, reffects ebmeans',
    'di "LAP_EBM_RC=" _rc'
  ))
  expect_identical(res_h1$status, 0L, info = res_h1$output)
  expect_manual_output_match(res_h1, "LAP_CONV=1")
  expect_manual_output_match(res_h1, "LAP_U_N=12")
  expect_manual_output_match(res_h1, "LAP_EBM_RC=198")

  # High 2: meglm family(gamma) /logs matches Stata (-2.648873, SE 0.0360505) on pig.dta
  res_h2 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'meglm weight week || id:, family(gamma) nolog',
      'di "GAM_LOGS=" %10.6f _b[/logs] " GAM_SE=" %10.6f _se[/logs]'
    ),
    data = "pig"
  )
  expect_identical(res_h2$status, 0L, info = res_h2$output)
  expect_manual_num_approx(res_h2, "GAM_LOGS", -2.648873, tol = 5e-3)
  expect_manual_num_approx(res_h2, "GAM_SE", 0.0360505, tol = 2e-3)

  # High 3: 2-stage svyset su2 + non-ME svy combined weights + 1-stage cluster svy: melogit + rejection of weights/vce
  res_h3 <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'gen ssu = _n',
      'gen w1 = 1 + mod(district, 3) * 0.5',
      'gen w2 = 1 + mod(_n, 4) * 0.25',
      'gen wcomb = w1 * w2',
      'svyset district, weight(w1) || ssu, weight(w2)',
      'svyset',
      'di "SVY_SU2=" r(su2) " SVY_STAGES=" r(stages)',
      'svy: regress age urban',
      'scalar b_svy = _b[urban]',
      'scalar pop_svy = e(N_pop)',
      'svy: mean age',
      'scalar m_svy = _b[age]',
      'svyset district [pw=wcomb]',
      'svy: regress age urban',
      'di "REG_DIFF=" %12.8f abs(_b[urban] - b_svy) " POP_DIFF=" %12.8f abs(e(N_pop) - pop_svy)',
      'svy: mean age',
      'di "MEAN_DIFF=" %12.8f abs(_b[age] - m_svy)',
      'svyset district [pw=w1]',
      'svy: melogit c_use urban age || district:, nolog',
      'scalar b_svy_me = _b[urban]',
      'melogit c_use urban age || district:, pweight(w1) nolog',
      'di "ME1S_DIFF=" %12.8f abs(_b[urban] - b_svy_me)',
      'svyset district [pw=w1]',
      'capture noisily svy: melogit c_use urban [pw=w2] || district:',
      'di "SVY_W_RC=" _rc',
      'capture noisily svy: melogit c_use urban || district:, vce(robust)',
      'di "SVY_VCE_RC=" _rc'
    ),
    data = "bangladesh"
  )
  expect_identical(res_h3$status, 0L, info = res_h3$output)
  expect_manual_output_match(res_h3, "SVY_SU2=ssu SVY_STAGES=2")
  expect_manual_num_approx(res_h3, "REG_DIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res_h3, "POP_DIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res_h3, "MEAN_DIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res_h3, "ME1S_DIFF", 0.0, tol = 1e-3)
  expect_manual_output_match(res_h3, "SVY_W_RC=101")
  expect_manual_output_match(res_h3, "SVY_VCE_RC=198")

  # High 4: 3-level mixed fw() matches expanded unweighted mixed; mixed weight types & crossed/laplace weights rejected
  res_h4 <- run_manual_example(c(
    'clear',
    'set obs 24',
    'gen r = int((_n - 1) / 8) + 1',
    'gen c = int((_n - 1) / 4) + 1',
    'set seed 123',
    'gen x = rnormal()',
    'gen y = 2 + 1.5 * x + 0.4 * r + 0.2 * c + rnormal(0, 0.5)',
    'gen w3 = cond(r == 1, 2, 1)',
    'gen w2 = cond(mod(c, 2) == 1, 2, 1)',
    'gen w1 = cond(mod(_n, 2) == 1, 2, 1)',
    'mixed y x [fw=w1] || r:, fw(w3) || c:, fw(w2) nolog',
    'scalar ll_fw = e(ll)',
    'scalar b_fw = _b[x]',
    'scalar se_fw = _se[x]',
    'scalar n_fw = e(N)',
    'preserve',
    'gen obs_id = _n',
    'expand w3',
    'bysort obs_id: gen r_rep = _n',
    'egen r_exp = group(r r_rep)',
    'expand w2',
    'bysort obs_id r_rep: gen c_rep = _n',
    'egen c_exp = group(r_exp c c_rep)',
    'expand w1',
    'quietly mixed y x || r_exp: || c_exp:, nolog',
    'di "FW3_NDIFF=" abs(e(N) - n_fw)',
    'di "FW3_LLDIFF=" %12.8f abs(e(ll) - ll_fw)',
    'di "FW3_BDIFF=" %12.8f abs(_b[x] - b_fw)',
    'di "FW3_SEDIFF=" %12.8f abs(_se[x] - se_fw)',
    'restore',
    'capture noisily mixed y x [fw=w1] || r:, pw(w3)',
    'di "MIX_WT_RC=" _rc',
    'gen yb = (y > 2)',
    'capture noisily melogit yb x [fw=w1] || r:, pw(w3)',
    'di "GLMM_WT_RC=" _rc',
    'capture noisily melogit yb x || _all: R.r, fw(w3) intm(laplace)',
    'di "CROSS_W_RC=" _rc',
    'capture noisily melogit yb x || r:, fw(w3) intm(laplace)',
    'di "LAP_W_RC=" _rc'
  ))
  expect_identical(res_h4$status, 0L, info = res_h4$output)
  expect_manual_output_match(res_h4, "MIX_WT_RC=198")
  expect_manual_output_match(res_h4, "GLMM_WT_RC=198")
  expect_manual_output_match(res_h4, "CROSS_W_RC=198")
  expect_manual_output_match(res_h4, "LAP_W_RC=198")
  expect_manual_num_approx(res_h4, "FW3_NDIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res_h4, "FW3_LLDIFF", 0.0, tol = 1e-3)
  expect_manual_num_approx(res_h4, "FW3_BDIFF", 0.0, tol = 1e-3)
  expect_manual_num_approx(res_h4, "FW3_SEDIFF", 0.0, tol = 1e-3)

  # High 5: dfmethod(anova) containment vs dfmethod(repeated) 2-level restriction
  res_h5 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: week, reml dfmethod(anova) nolog',
      'estat df, method(anova)',
      'matrix DFA = r(df)',
      'di "ANOVA_WEEK_DF=" DFA[1,1]',
      'estat df, method(repeated)',
      'matrix DFR = r(df)',
      'di "REP_WEEK_DF=" DFR[1,1]',
      'use "veneer.dta", clear',
      'capture noisily mixed gcf followup || patient: || tooth:, reml dfmethod(repeated) nolog',
      'di "REP3_RC=" _rc'
    ),
    data = c("pig", "veneer")
  )
  expect_identical(res_h5$status, 0L, info = res_h5$output)
  expect_manual_num_approx(res_h5, "ANOVA_WEEK_DF", 47.0, tol = 1e-6)
  expect_manual_num_approx(res_h5, "REP_WEEK_DF", 383.0, tol = 1e-6)
  expect_manual_output_match(res_h5, "REP3_RC=198")

  # Medium 1: by() on non-independent residuals, constraints() on mixed, emonly, noci/nopvalues, nested meglm constraints
  res_m1 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'capture noisily mixed weight week || id:, residuals(ar 1, t(week) by(week)) nolog',
      'di "BY_AR_RC=" _rc',
      'constraint 1 _b[week] = 6',
      'capture noisily mixed weight week || id:, constraints(1) nolog',
      'di "MIX_CSTR_RC=" _rc',
      'capture noisily mixed weight week || id:, emonly nolog',
      'di "EMONLY_RC=" _rc',
      'di "NOCI_BEGIN"',
      'mixed weight week || id:, noci nolog',
      'di "NOCI_END"',
      'di "NOPV_BEGIN"',
      'mixed weight week || id:, nopvalues nolog',
      'di "NOPV_END"',
      'use "bangladesh.dta", clear',
      'gen c2 = mod(_n, 2) + 1',
      'constraint 2 _b[/var(_cons[district>c2])] = 0.5',
      'meglm c_use urban || district: || c2:, family(bernoulli) constraints(2) nolog',
      'di "NEST_CSTR_OK=" e(converged)',
      'constraint 3 _b[/var(_cons[district>c2])] = 0',
      'capture noisily meglm c_use urban || district: || c2:, family(bernoulli) constraints(3) nolog',
      'di "ZERO_CSTR_RC=" _rc'
    ),
    data = c("pig", "bangladesh")
  )
  expect_identical(res_m1$status, 0L, info = res_m1$output)
  expect_manual_output_match(res_m1, "BY_AR_RC=198")
  expect_manual_output_match(res_m1, "MIX_CSTR_RC=198")
  expect_manual_output_match(res_m1, "EMONLY_RC=198")
  noci_sec <- manual_section(res_m1, "NOCI_BEGIN", "NOCI_END")
  expect_false(any(grepl("conf\\. interval", noci_sec$lines)))
  nopv_sec <- manual_section(res_m1, "NOPV_BEGIN", "NOPV_END")
  expect_false(any(grepl("P>\\|z\\|", nopv_sec$lines)))
  expect_manual_output_match(res_m1, "NEST_CSTR_OK=1")
  expect_manual_output_match(res_m1, "ZERO_CSTR_RC=198")

  # Medium 2: Gaussian log-link GLMM converges cleanly when y > 2 * mu
  res_m2 <- run_manual_example(c(
    'clear',
    'set obs 60',
    'set seed 42',
    'gen id = int((_n - 1) / 6) + 1',
    'gen x = rnormal()',
    'gen y = exp(0.5 + 0.3 * x) + cond(mod(_n, 10) == 0, 8, rnormal(0, 0.2))',
    'replace y = max(y, 0.1)',
    'meglm y x || id:, family(gaussian) link(log) nolog',
    'di "GLOG_CONV=" e(converged)'
  ))
  expect_identical(res_m2$status, 0L, info = res_m2$output)
  expect_manual_output_match(res_m2, "GLOG_CONV=1")

  # Medium 3: menl initial(..., fixed), sd(...), quoted if/in & if(...), bare define(a: x), tsset fallback
  res_m3 <- run_manual_example(c(
    'clear',
    'set obs 40',
    'set seed 77',
    'gen id = int((_n - 1) / 4) + 1',
    'gen t = mod(_n - 1, 4) + 1',
    'tsset id t',
    'gen x = rnormal()',
    'gen grp = cond(mod(_n, 2) == 0, "in a", "out")',
    'gen y = 1.0 + 0.8 * x + 0.1 * rnormal()',
    'menl y = {b0} + {b1} * {a:} + {U0[id]}, define(a: x) initial({b0} 5.0, fixed) nolog',
    'di "MN_B0=" %10.6f _b[/b0]',
    'menl y = {b0} + {b1} * x + {U0[id]} if grp == "in a", initial(sd(U0[id]) 0.5) nolog',
    'di "MN_IFQ_N=" e(N)',
    'menl y = {b0} + {b1} * x + {U0[id]} if(x>0), nolog',
    'di "MN_IFP_CONV=" e(converged)',
    'menl y = {b0} + {b1} * L.{s:}, tsinit({s:} = 1.0) tsmissing nolog',
    'di "MN_TSSET_CONV=" e(converged)'
  ))
  expect_identical(res_m3$status, 0L, info = res_m3$output)
  expect_manual_num_approx(res_m3, "MN_B0", 1.0, tol = 0.25)
  expect_manual_output_match(res_m3, "MN_IFQ_N=20")
  expect_manual_output_match(res_m3, "MN_IFP_CONV=1")
  expect_manual_output_match(res_m3, "MN_TSSET_CONV=1")

  # Medium 4: mixed rstandard panel grouping with trailing _all
  res_m4 <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'mixed weight week || id: || _all: R.week, residuals(ar 1, t(week)) nolog',
      'predict rs, rstandard',
      'count if !missing(rs)',
      'di "RS_N=" r(N)'
    ),
    data = "pig"
  )
  expect_identical(res_m4$status, 0L, info = res_m4$output)
  expect_manual_output_match(res_m4, "RS_N=432")

  # Low 1 & Low 2: estat icc binomial(n>1) + r(ci1), estat sd level(90), graph save ./tmp_audit7_gph
  res_l <- run_manual_example(c(
    'clear',
    'set obs 40',
    'set seed 9',
    'gen id = int((_n - 1) / 4) + 1',
    'gen n_tr = 10',
    'gen y = rbinomial(n_tr, 0.5)',
    'gen x = rnormal()',
    'meglm y x || id:, family(binomial n_tr) link(logit) nolog',
    'capture noisily estat icc',
    'di "ICC_BIN_RC=" _rc',
    'gen yb = (y >= 5)',
    'melogit yb x || id:, nolog',
    'estat icc',
    'matrix CI2 = r(ci2)',
    'di "CI2_DIMS=" rowsof(CI2) "x" colsof(CI2)',
    'di "SD90_BEGIN"',
    'estat sd, level(90)',
    'di "SD90_END"',
    'scatter y x',
    'graph save ./tmp_audit7_gph, replace'
  ))
  expect_identical(res_l$status, 0L, info = res_l$output)
  expect_manual_output_match(res_l, "ICC_BIN_RC=321")
  expect_manual_output_match(res_l, "CI2_DIMS=1x2")
  sd90_sec <- manual_section(res_l, "SD90_BEGIN", "SD90_END")
  expect_true(any(grepl("90% conf\\. interval", sd90_sec$lines)))
  expect_manual_output_match(res_l, "\\./tmp_audit7_gph\\.gph saved")
})

test_that("Audit8: menl initial fixed/eq, mixed pwscale/reml/BLUPs/rstandard, 3-stage svyset, mcaghermite Cholesky, menl residuals/ctar1/margins, anova R.var/factor, mixed residuals/t/metric, replay CIs, quad guard, fixed PSD, binomial(1) icc, empty df", {
  # H1: menl initial(..., fixed) estimates params (not frozen) and initial({eq:} #) works
  res_h1 <- run_manual_example(c(
    'clear',
    'set obs 40',
    'set seed 31',
    'gen id = int((_n - 1) / 4) + 1',
    'gen x = rnormal()',
    'gen y = 1.0 + 0.8 * x + 0.1 * rnormal()',
    'menl y = {phi1: x _cons} + {U0[id]}, initial({phi1:} 0.5) nolog',
    'di "EQINIT_OK=" e(converged)',
    'menl y = {b0} + {b1} * x + {U0[id]}, initial({b0} 5.0, fixed) nolog',
    'di "FIXINIT_B0=" %10.6f _b[/b0]'
  ))
  expect_identical(res_h1$status, 0L, info = res_h1$output)
  expect_manual_output_match(res_h1, "EQINIT_OK=1")
  expect_manual_num_approx(res_h1, "FIXINIT_B0", 1.0, tol = 0.25)

  # H2: mixed default unscaled pweights, pwscale/reml/iweight guards, 3-level fw BLUPs, rstandard expr weights
  res_h2 <- run_manual_example(
    c(
      'use "pisa2000.dta", clear',
      'mixed isei female high_school [pw=w_fstuwt] || id_school:, pweight(wnrschbw) nolog',
      'scalar b_unsc = _b[female]',
      'mixed isei female high_school [pw=w_fstuwt] || id_school:, pweight(wnrschbw) pwscale(size) nolog',
      'di "PWS_DIFF=" %10.6f abs(_b[female] - b_unsc)',
      'predict rs_expr, rstandard',
      'count if !missing(rs_expr)',
      'di "RS_EXPR_N=" r(N)',
      'capture noisily mixed isei female [pw=w_fstuwt] || id_school:, pweight(wnrschbw) pwscale(size) reml',
      'di "REML_PW=" _rc',
      'capture noisily mixed isei female [iw=w_fstuwt] || id_school:',
      'di "IW_RC=" _rc',
      'capture noisily estat wcorrelation',
      'di "WCORR_W_RC=" _rc',
      'clear',
      'set obs 24',
      'gen r = int((_n - 1) / 8) + 1',
      'gen c = int((_n - 1) / 4) + 1',
      'set seed 123',
      'gen x = rnormal()',
      'gen y = 2 + 1.5 * x + 0.4 * r + 0.2 * c + rnormal(0, 0.5)',
      'gen w3 = cond(r == 1, 2, 1)',
      'gen w2 = cond(mod(c, 2) == 1, 2, 1)',
      'gen w1 = cond(mod(_n, 2) == 1, 2, 1)',
      'mixed y x [fw=w1] || r:, fw(w3) || c:, fw(w2) nolog',
      'predict u3_w u2_w, reffects',
      'predict s3_w s2_w, reses',
      'di "BLUP_W3=" %10.6f u3_w[1] " BLUP_W2=" %10.6f u2_w[1] " SE_W3=" %10.6f s3_w[1] " SE_W2=" %10.6f s2_w[1]',
      'preserve',
      'gen obs_id = _n',
      'expand w3',
      'bysort obs_id: gen r_rep = _n',
      'egen r_exp = group(r r_rep)',
      'expand w2',
      'bysort obs_id r_rep: gen c_rep = _n',
      'egen c_exp = group(r_exp c c_rep)',
      'expand w1',
      'quietly mixed y x || r_exp: || c_exp:, nolog',
      'predict u3_e u2_e, reffects',
      'predict s3_e s2_e, reses',
      'di "BLUP_E3=" %10.6f u3_e[1] " BLUP_E2=" %10.6f u2_e[1] " SE_E3=" %10.6f s3_e[1] " SE_E2=" %10.6f s2_e[1]',
      'restore',
      'capture noisily mixed y x [pw=w1] || r:, pw(w3) || c:, pw(w2) pwscale(size)',
      'di "PWS3_RC=" _rc'
    ),
    data = "pisa2000"
  )
  expect_identical(res_h2$status, 0L, info = res_h2$output)
  pws_diff <- as.numeric(sub(".*PWS_DIFF=([0-9.eE+-]+).*", "\\1", paste(res_h2$output, collapse = "\n")))
  expect_true(is.finite(pws_diff) && pws_diff > 1e-4)
  expect_manual_output_match(res_h2, "REML_PW=198")
  expect_manual_output_match(res_h2, "IW_RC=101")
  expect_manual_output_match(res_h2, "PWS3_RC=198")
  out_h2 <- paste(res_h2$output, collapse = "\n")
  bw3 <- as.numeric(sub(".*BLUP_W3=([0-9.eE+-]+).*", "\\1", out_h2))
  be3 <- as.numeric(sub(".*BLUP_E3=([0-9.eE+-]+).*", "\\1", out_h2))
  bw2 <- as.numeric(sub(".*BLUP_W2=([0-9.eE+-]+).*", "\\1", out_h2))
  be2 <- as.numeric(sub(".*BLUP_E2=([0-9.eE+-]+).*", "\\1", out_h2))
  sw3 <- as.numeric(sub(".*SE_W3=([0-9.eE+-]+).*", "\\1", out_h2))
  se3 <- as.numeric(sub(".*SE_E3=([0-9.eE+-]+).*", "\\1", out_h2))
  sw2 <- as.numeric(sub(".*SE_W2=([0-9.eE+-]+).*", "\\1", out_h2))
  se2 <- as.numeric(sub(".*SE_E2=([0-9.eE+-]+).*", "\\1", out_h2))
  expect_true(abs(bw3 - be3) < 1e-3 && abs(bw2 - be2) < 1e-3)
  expect_true(abs(sw3 - se3) < 1e-3 && abs(sw2 - se2) < 1e-3)

  # H3: 3-stage svyset with global options on final stage + overall [pw=...]
  res_h3 <- run_manual_example(c(
    'clear',
    'set obs 48',
    'set seed 17',
    'gen r = int((_n - 1) / 16) + 1',
    'gen c = int((_n - 1) / 8) + 1',
    'gen w3 = 1 + mod(r, 2) * 0.5',
    'gen w2 = 1 + mod(c, 2) * 0.5',
    'gen w1 = 1 + mod(_n, 3) * 0.25',
    'gen x = rnormal()',
    'gen y = (1 + x + rnormal() > 0.5)',
    'svyset r, weight(w3) || c, weight(w2) || _n, weight(w1) vce(linearized)',
    'svyset',
    'di "S3_STAGES=" r(stages) " S3_SU2=" r(su2) " S3_SU3=" r(su3)',
    'svy: meglm y x || r: || c:, family(bernoulli) link(logit) nolog',
    'di "S3_ME_CONV=" e(converged)',
    'gen w_all = w3 * w2 * w1',
    'svy: regress y x',
    'scalar b_s3 = _b[x]',
    'svyset r [pw=w_all] || _n',
    'svy: regress y x',
    'di "S3_REG_DIFF=" %10.6f abs(_b[x] - b_s3)',
    'svy: melogit y x || r:, nolog',
    'scalar b_ov = _b[x]',
    'melogit y x [pw=w_all] || r:, nolog',
    'di "OV_ME_DIFF=" %10.6f abs(_b[x] - b_ov)'
  ))
  expect_identical(res_h3$status, 0L, info = res_h3$output)
  expect_manual_output_match(res_h3, "S3_STAGES=3 S3_SU2=c S3_SU3=_n")
  expect_manual_output_match(res_h3, "S3_ME_CONV=1")
  expect_manual_num_approx(res_h3, "S3_REG_DIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res_h3, "OV_ME_DIFF", 0.0, tol = 1e-3)

  # H4: mcaghermite(1) matches laplace on correlated q>=2 REs + pcaghermite/pclaplace family restriction
  res_h4 <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'melogit c_use urban age || district: urban, cov(unstructured) intm(laplace) nolog',
      'scalar ll_lap = e(ll)',
      'melogit c_use urban age || district: urban, cov(unstructured) intm(mcaghermite) intp(1) nolog',
      'di "MCA_LAP_DIFF=" %10.6f abs(e(ll) - ll_lap)',
      'capture noisily meprobit c_use urban || district:, intm(pcaghermite)',
      'di "PR_PCA_RC=" _rc',
      'capture noisily meprobit c_use urban || district:, intm(pclaplace)',
      'di "PR_PCL_RC=" _rc',
      'melogit c_use urban || district:, intm(pcaghermite) nolog',
      'di "LO_PCA_OK=" e(converged)'
    ),
    data = "bangladesh"
  )
  expect_identical(res_h4$status, 0L, info = res_h4$output)
  expect_manual_num_approx(res_h4, "MCA_LAP_DIFF", 0.0, tol = 1e-2)
  expect_manual_output_match(res_h4, "PR_PCA_RC=198")
  expect_manual_output_match(res_h4, "PR_PCL_RC=198")
  expect_manual_output_match(res_h4, "LO_PCA_OK=1")

  # M1, M4, M5: menl residual validation, ctar1 logitrho, margins dydx, noci/nopvalues
  res_mn <- run_manual_example(
    c(
      'use "glucose.dta", clear',
      'capture noisily menl glucose = {b0} + {U[subject]}, resvariance(linear time)',
      'di "MN_LIN_RC=" _rc',
      'capture noisily menl glucose = {b0} + {U[subject]}, resvariance(power time)',
      'di "MN_PWR_RC=" _rc',
      'capture noisily menl glucose = {b0} + {U[subject]}, rescorrelation(ar 2, t(time))',
      'di "MN_AR2_RC=" _rc',
      'capture noisily menl glucose = {b0} + {U[subject]}, rescorrelation(ar 1)',
      'di "MN_NOT_RC=" _rc',
      'capture noisily menl glucose = {b0} + {U[subject]}, resvariance(power _yhat) rescorrelation(ar 1, t(time))',
      'di "MN_DUP_RC=" _rc',
      'menl glucose = {b0} + {U[subject]}, rescovariance(exchangeable) nolog',
      'di "MN_EX_DEF=" e(converged)',
      'menl glucose = {phi1:} + {phi2:}*c.time#c.time#c.time*exp(-{phi3:}*time), define(phi1: i.guar U1[subject]) define(phi2: i.guar UU2[subject>guar]) define(phi3: i.guar, xb) rescorrelation(ctar1, t(time)) noci nopvalues nolog',
      'di "CTAR_LRHO_OK=" !missing(_b[/Residual:logitrho])',
      'use "pig.dta", clear',
      'mixed weight week || id:, nolog',
      'mixed, level(90)',
      'estat sd, level(90)',
      'estat sd, variance level(90)',
      'di "NOCI_PV_B"',
      'mixed weight week || id:, noci nopvalues nolog',
      'di "NOCI_PV_E"',
      'di "ESTM_B"',
      'mixed weight week || id:, estmetric noci nopvalues nolog',
      'di "ESTM_E"'
    ),
    data = c("glucose", "pig")
  )
  expect_identical(res_mn$status, 0L, info = res_mn$output)
  expect_manual_output_match(res_mn, "MN_LIN_RC=198")
  expect_manual_output_match(res_mn, "MN_PWR_RC=198")
  expect_manual_output_match(res_mn, "MN_AR2_RC=198")
  expect_manual_output_match(res_mn, "MN_NOT_RC=198")
  expect_manual_output_match(res_mn, "MN_DUP_RC=198")
  expect_manual_output_match(res_mn, "MN_EX_DEF=1")
  expect_manual_output_match(res_mn, "CTAR_LRHO_OK=1")
  npv_sec <- manual_section(res_mn, "NOCI_PV_B", "NOCI_PV_E")
  expect_false(any(grepl("conf\\. interval|P>\\|z\\|", npv_sec$lines)))
  estm_sec <- manual_section(res_mn, "ESTM_B", "ESTM_E")
  expect_false(any(grepl("conf\\. interval|P>\\|z\\|", estm_sec$lines)))

  # M2, M3, L1, L2, L3
  res_rest <- run_manual_example(c(
    'clear',
    'set obs 60',
    'set seed 44',
    'gen subj = int((_n - 1) / 6) + 1',
    'gen treat = mod(_n - 1, 3)',
    'gen t = mod(_n - 1, 6) + 1',
    'gen t_frac = t * 0.25',
    'gen x1 = rnormal()',
    'gen x2 = rnormal()',
    'gen y = 1 + 0.5 * treat + 0.3 * x1 + rnormal()',
    'mixed y i.treat || subj: i.treat, reml dfmethod(anova) nolog',
    'estat df, method(anova)',
    'matrix DFF = r(df)',
    'di "FAC_DF1=" DFF[1,1]',
    'capture noisily mixed y x1 || subj:, residuals(ar 1)',
    'di "AR_NOT_RC=" _rc',
    'capture noisily mixed y x1 || subj:, residuals(exponential)',
    'di "EXP_NOT_RC=" _rc',
    'capture noisily mixed y x1 || subj:, residuals(ar 1, t(t_frac))',
    'di "AR_FRAC_RC=" _rc',
    'capture noisily mixed y x1 || _all: R.treat, cov(unstructured)',
    'di "R_UN_RC=" _rc',
    'mixed y x1 || subj:, residuals(toeplitz, t(t)) nolog',
    'di "TOEP_DEF_OK=" e(converged)',
    'mixed y x1 || subj:, residuals(banded, t(t)) nolog',
    'di "BAND_DEF_OK=" e(converged)',
    'mixed y x1 || subj:, residuals(spexponential, coordinates(x1 x2) metric(maximum)) nolog',
    'di "MET_MAX_OK=" e(converged)',
    'gen yb = (y > 1)',
    'gen z1 = rnormal()',
    'gen z2 = rnormal()',
    'gen z3 = rnormal()',
    'gen z4 = rnormal()',
    'gen z5 = rnormal()',
    'capture noisily melogit yb x1 x2 || subj: z1 z2 z3 z4 z5, intpoints(7)',
    'di "QUAD_OVF_RC=" _rc',
    'di "ID_LBL_B"',
    'melogit yb x1 x2 || subj: x1 x2, nocons cov(identity) nolog',
    'di "ID_LBL_E"',
    'matrix badF = (1, 2 \\ 2, 1)',
    'capture noisily melogit yb x1 || subj: x1, cov(fixed(badF))',
    'di "BAD_PSD_RC=" _rc',
    'meglm yb x1 || subj:, family(binomial 1) link(logit) nolog',
    'estat icc',
    'di "BIN1_ICC_OK=" !missing(r(icc2))',
    'mixed y, noconstant || subj:, reml nolog',
    'estat df, post',
    'di "EMPTY_DF_OK=1"'
  ))
  expect_identical(res_rest$status, 0L, info = res_rest$output)
  expect_manual_output_match(res_rest, "AR_NOT_RC=198")
  expect_manual_output_match(res_rest, "EXP_NOT_RC=198")
  expect_manual_output_match(res_rest, "AR_FRAC_RC=459")
  expect_manual_output_match(res_rest, "R_UN_RC=198")
  expect_manual_output_match(res_rest, "TOEP_DEF_OK=1")
  expect_manual_output_match(res_rest, "BAND_DEF_OK=1")
  expect_manual_output_match(res_rest, "MET_MAX_OK=1")
  expect_manual_output_match(res_rest, "QUAD_OVF_RC=498")
  expect_manual_output_match(res_rest, "BAD_PSD_RC=506")
  expect_manual_output_match(res_rest, "BIN1_ICC_OK=1")
  expect_manual_output_match(res_rest, "EMPTY_DF_OK=1")
  id_sec <- manual_section(res_rest, "ID_LBL_B", "ID_LBL_E")
  expect_true(any(grepl("var\\(x1 x2\\)", id_sec$lines)))
  fac_df <- as.numeric(sub(".*FAC_DF1=([0-9.eE+-]+).*", "\\1", paste(res_rest$output, collapse = "\n")))
  expect_true(is.finite(fac_df) && abs(fac_df - 18.0) < 1e-6)
})
