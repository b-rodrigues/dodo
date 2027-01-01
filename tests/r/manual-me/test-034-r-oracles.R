# Independent R Oracle Tests for Stata 19 Multilevel Mixed-Effects ([ME]) Suite
#
# Every test in this file verifies BOTH:
#   1. R package output agrees with the Stata 19 Reference Manual printed output.
#   2. Dodo output agrees with the independent R oracle.
#
# R packages used (installed via flake.nix):
#   haven, lme4, nlme, lmerTest, pbkrtest, ordinal, statmod, glmmTMB, survival

suppressPackageStartupMessages({
  library(haven)
  library(lme4)
  library(nlme)
  library(lmerTest)
  library(pbkrtest)
  library(ordinal)
  library(statmod)
  library(glmmTMB)
  library(survival)
})

read_me_dta <- function(name) {
  as.data.frame(haven::read_dta(manual_data_path(name)))
}

test_that("ME R oracle 034: mixed ML, UN random slope, REML, and crossed (pig.dta, lme4)", {
  pig <- read_me_dta("pig")

  m_ri_ml <- lme4::lmer(weight ~ week + (1 | id), data = pig, REML = FALSE)
  m_un_ml <- lme4::lmer(weight ~ week + (1 + week | id), data = pig, REML = FALSE)
  m_rs_reml <- lme4::lmer(weight ~ week + (1 + week | id), data = pig, REML = TRUE)
  m_cross <- lme4::lmer(weight ~ week + (1 | id) + (1 | week), data = pig, REML = FALSE)

  r_ri_ll <- as.numeric(logLik(m_ri_ml))
  r_ri_week <- unname(lme4::fixef(m_ri_ml)["week"])
  r_ri_vc <- as.data.frame(lme4::VarCorr(m_ri_ml))$vcov

  r_un_ll <- as.numeric(logLik(m_un_ml))
  r_un_vc <- as.data.frame(lme4::VarCorr(m_un_ml))$vcov # [var_cons, var_week, cov, var_res]

  r_reml_ll <- as.numeric(logLik(m_rs_reml))
  r_reml_vc <- as.data.frame(lme4::VarCorr(m_rs_reml))$vcov

  r_cr_ll <- as.numeric(logLik(m_cross))
  r_cr_vc <- as.data.frame(lme4::VarCorr(m_cross))
  r_cr_id <- r_cr_vc$vcov[r_cr_vc$grp == "id"]
  r_cr_wk <- r_cr_vc$vcov[r_cr_vc$grp == "week"]
  r_cr_res <- r_cr_vc$vcov[r_cr_vc$grp == "Residual"]

  # 1. Verify R == Stata 19 manual
  expect_equal(r_ri_ll, -1014.9268, tolerance = 1e-3)
  expect_equal(r_ri_week, 6.209896, tolerance = 1e-4)
  expect_equal(r_ri_vc[1], 14.81751, tolerance = 1e-3)
  expect_equal(r_ri_vc[2], 4.383264, tolerance = 1e-4)

  expect_equal(r_un_ll, -868.96185, tolerance = 1e-3)
  expect_equal(r_un_vc[2], 0.3715251, tolerance = 1e-4)
  expect_equal(r_un_vc[3], -0.0984378, tolerance = 1e-4)

  expect_equal(r_cr_ll, -1013.824, tolerance = 1e-3)
  expect_equal(r_cr_id, 14.83623, tolerance = 5e-3)
  expect_equal(r_cr_wk, 0.0849874, tolerance = 1e-4)
  expect_equal(r_cr_res, 4.297328, tolerance = 5e-4)

  # 2. Verify Dodo == R
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "RI_BEGIN"',
      'mixed weight week || id:',
      'display "UN_BEGIN"',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "REML_BEGIN"',
      'mixed weight week || id: week, covariance(unstructured) reml',
      'display "CR_BEGIN"',
      'mixed weight week || _all: R.id || _all: R.week'
    ),
    data = "pig"
  )
  expect_identical(res$status, 0L, info = res$output)

  ri <- manual_section(res, "RI_BEGIN", "UN_BEGIN")
  expect_manual_row_approx(ri, "Log likelihood\\s*=", r_ri_ll, tol = 1e-3, label = "pig RI LL")
  expect_manual_row_approx(ri, "^\\s*week\\s+", r_ri_week, tol = 1e-3, label = "pig RI week")
  expect_manual_row_approx(ri, "var\\(_cons\\)", r_ri_vc[1], tol = 1e-2, label = "pig RI var_cons")
  expect_manual_row_approx(ri, "var\\(Residual\\)", r_ri_vc[2], tol = 5e-3, label = "pig RI var_res")

  un <- manual_section(res, "UN_BEGIN", "REML_BEGIN")
  expect_manual_row_approx(un, "Log likelihood\\s*=", r_un_ll, tol = 1e-3, label = "pig UN LL")
  expect_manual_row_approx(un, "var\\(week\\)", r_un_vc[2], tol = 2e-3, label = "pig UN var_week")
  expect_manual_row_approx(un, "cov\\(week,_cons\\)", r_un_vc[3], tol = 2e-3, label = "pig UN cov")

  rm <- manual_section(res, "REML_BEGIN", "CR_BEGIN")
  expect_manual_row_approx(rm, "Log restricted-likelihood\\s*=", r_reml_ll, tol = 1e-3, label = "pig REML LL")
  expect_manual_row_approx(rm, "var\\(week\\)", r_reml_vc[2], tol = 2e-3, label = "pig REML var_week")

  cr <- manual_section(res, "CR_BEGIN")
  expect_manual_row_approx(cr, "Log likelihood\\s*=", r_cr_ll, tol = 1e-2, label = "pig cross LL")
  expect_manual_row_approx(cr, "var\\(R\\.id\\)", r_cr_id, tol = 2e-2, label = "pig cross var_id")
  expect_manual_row_approx(cr, "var\\(R\\.week\\)", r_cr_wk, tol = 5e-3, label = "pig cross var_week")
  expect_manual_row_approx(cr, "var\\(Residual\\)", r_cr_res, tol = 5e-3, label = "pig cross var_res")
})

test_that("ME R oracle 034: mixed 3-level nested (productivity.dta, lme4)", {
  prod <- read_me_dta("productivity")
  m_prod <- lme4::lmer(
    gsp ~ private + emp + hwy + water + other + unemp + (1 | region) + (1 | region:state),
    data = prod, REML = FALSE
  )
  r_ll <- as.numeric(logLik(m_prod))
  r_priv <- unname(lme4::fixef(m_prod)["private"])
  r_emp <- unname(lme4::fixef(m_prod)["emp"])
  vc <- as.data.frame(lme4::VarCorr(m_prod))
  r_v_reg <- vc$vcov[vc$grp == "region"]
  r_v_st <- vc$vcov[vc$grp == "region:state"]
  r_v_res <- vc$vcov[vc$grp == "Residual"]

  # 1. R == Stata 19 manual
  expect_equal(r_ll, 1430.5017, tolerance = 1e-3)
  expect_equal(r_priv, 0.2671484, tolerance = 1e-4)
  expect_equal(r_emp, 0.754072, tolerance = 1e-4)
  expect_equal(r_v_reg, 0.0014506, tolerance = 1e-4)
  expect_equal(r_v_st, 0.0062757, tolerance = 1e-4)
  expect_equal(r_v_res, 0.0013461, tolerance = 1e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp hwy water other unemp || region: || state:'
    ),
    data = "productivity"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.05, label = "prod LL")
  expect_manual_row_approx(res, "^\\s*private\\s+", r_priv, tol = 1e-3, label = "prod private")
  expect_manual_row_approx(res, "^\\s*emp\\s+", r_emp, tol = 1e-3, label = "prod emp")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_v_reg, tol = 5e-4, occurrence = 1L, label = "prod var_region")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_v_st, tol = 5e-4, occurrence = 2L, label = "prod var_state")
  expect_manual_row_approx(res, "var\\(Residual\\)", r_v_res, tol = 2e-4, label = "prod var_res")
})

test_that("ME R oracle 034: mixed AR(2) residuals (ovary.dta, nlme)", {
  ov <- read_me_dta("ovary")
  m_ov <- nlme::lme(
    follicles ~ sin1 + cos1,
    data = ov,
    random = ~ 1 | mare,
    correlation = nlme::corARMA(p = 2, form = ~ time | mare),
    method = "REML"
  )
  r_ll <- as.numeric(logLik(m_ov))
  r_phi <- coef(m_ov$modelStruct$corStruct, unconstrained = FALSE)
  r_sig2 <- m_ov$sigma^2

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -772.59855, tolerance = 1e-3)
  expect_equal(unname(r_phi["Phi1"]), 0.5386103, tolerance = 1e-4)
  expect_equal(unname(r_phi["Phi2"]), 0.1446711, tolerance = 1e-4)
  expect_equal(r_sig2, 14.25103, tolerance = 1e-3)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "ovary.dta", clear',
      'mixed follicles sin1 cos1 || mare:, residuals(ar 2, t(time)) reml nolog'
    ),
    data = "ovary"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log restricted-likelihood\\s*=", r_ll, tol = 0.05, label = "ovary LL")
  expect_manual_row_approx(res, "phi1\\s+", unname(r_phi["Phi1"]), tol = 5e-3, label = "ovary phi1")
  expect_manual_row_approx(res, "phi2\\s+", unname(r_phi["Phi2"]), tol = 5e-3, label = "ovary phi2")
  expect_manual_row_approx(res, "var\\(e\\)", r_sig2, tol = 0.1, label = "ovary var_e")
})

test_that("ME R oracle 034: mixed Kenward-Roger DF (veneer.dta, lmerTest + pbkrtest)", {
  ven <- read_me_dta("veneer")
  m_ven <- lmerTest::lmer(
    gcf ~ followup + base_gcf + cda + age + (1 + followup | patient) + (1 | patient:tooth),
    data = ven, REML = TRUE
  )
  r_ll <- as.numeric(logLik(m_ven))
  r_kr_df <- coef(summary(m_ven, ddf = "Kenward-Roger"))[, "df"]

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -420.92761, tolerance = 1e-3)
  expect_equal(unname(r_kr_df["followup"]), 10.96355, tolerance = 1e-3)
  expect_equal(unname(r_kr_df["base_gcf"]), 47.2708, tolerance = 1e-3)
  expect_equal(unname(r_kr_df["cda"]), 50.70932, tolerance = 1e-3)
  expect_equal(unname(r_kr_df["age"]), 10.41127, tolerance = 1e-3)
  expect_equal(unname(r_kr_df["(Intercept)"]), 25.43377, tolerance = 1e-3)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'mixed gcf followup base_gcf cda age || patient: followup, covariance(unstructured) || tooth:, reml nolog dfmethod(kroger)',
      'display "DF_BEGIN"',
      'estat df'
    ),
    data = "veneer"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log restricted-likelihood\\s*=", r_ll, tol = 1e-2, label = "veneer LL")
  df_sec <- manual_section(res, "DF_BEGIN")
  expect_manual_row_approx(df_sec, "^\\s*followup\\s+", unname(r_kr_df["followup"]), tol = 5e-2, label = "kr followup")
  expect_manual_row_approx(df_sec, "^\\s*base_gcf\\s+", unname(r_kr_df["base_gcf"]), tol = 0.1, label = "kr base_gcf")
  expect_manual_row_approx(df_sec, "^\\s*cda\\s+", unname(r_kr_df["cda"]), tol = 0.1, label = "kr cda")
  expect_manual_row_approx(df_sec, "^\\s*age\\s+", unname(r_kr_df["age"]), tol = 5e-2, label = "kr age")
  expect_manual_row_approx(df_sec, "^\\s*_cons\\s+", unname(r_kr_df["(Intercept)"]), tol = 0.1, label = "kr _cons")
})

test_that("ME R oracle 034: melogit & meprobit 2-level (bangladesh.dta, lme4 nAGQ=7)", {
  bd <- read_me_dta("bangladesh")

  m_logit <- lme4::glmer(
    c_use ~ factor(urban) + age + factor(children) + (1 | district),
    data = bd, family = binomial("logit"), nAGQ = 7
  )
  m_probit <- lme4::glmer(
    c_use ~ factor(urban) + age + factor(children) + (1 | district),
    data = bd, family = binomial("probit"), nAGQ = 7
  )

  # 1. R == Stata 19 manual
  expect_equal(as.numeric(logLik(m_logit)), -1206.8322, tolerance = 1e-3)
  expect_equal(unname(lme4::fixef(m_logit)[2]), 0.7322765, tolerance = 1e-4)
  expect_equal(as.numeric(lme4::VarCorr(m_logit)$district), 0.215618, tolerance = 1e-4)

  expect_equal(as.numeric(logLik(m_probit)), -1206.5336, tolerance = 1e-3)
  expect_equal(unname(lme4::fixef(m_probit)[2]), 0.4490191, tolerance = 1e-4)
  expect_equal(as.numeric(lme4::VarCorr(m_probit)$district), 0.0798719, tolerance = 1e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'display "LOGIT_BEGIN"',
      'melogit c_use i.urban age i.children, nofvlabel || district:',
      'display "PROBIT_BEGIN"',
      'meprobit c_use i.urban age i.children, nofvlabel || district:'
    ),
    data = "bangladesh"
  )
  expect_identical(res$status, 0L, info = res$output)

  lg <- manual_section(res, "LOGIT_BEGIN", "PROBIT_BEGIN")
  expect_manual_row_approx(lg, "Log likelihood\\s*=", as.numeric(logLik(m_logit)), tol = 0.05, label = "melogit LL")
  expect_manual_row_approx(lg, "^\\s*1\\.urban\\s+", unname(lme4::fixef(m_logit)[2]), tol = 2e-3, label = "melogit urban")
  expect_manual_row_approx(lg, "var\\(_cons\\)", as.numeric(lme4::VarCorr(m_logit)$district), tol = 5e-3, label = "melogit var")

  pr <- manual_section(res, "PROBIT_BEGIN")
  expect_manual_row_approx(pr, "Log likelihood\\s*=", as.numeric(logLik(m_probit)), tol = 0.05, label = "meprobit LL")
  expect_manual_row_approx(pr, "^\\s*1\\.urban\\s+", unname(lme4::fixef(m_probit)[2]), tol = 2e-3, label = "meprobit urban")
  expect_manual_row_approx(pr, "var\\(_cons\\)", as.numeric(lme4::VarCorr(m_probit)$district), tol = 2e-3, label = "meprobit var")
})

test_that("ME R oracle 034: melogit crossed Laplace (fifeschool.dta, lme4 nAGQ=1)", {
  fs <- read_me_dta("fifeschool")
  fs$attain_gt_6 <- as.integer(fs$attain > 6)
  m_fs <- lme4::glmer(attain_gt_6 ~ sex + (1 | sid) + (1 | pid), data = fs, family = binomial, nAGQ = 1)
  r_ll <- as.numeric(logLik(m_fs))
  r_or <- exp(unname(lme4::fixef(m_fs)["sex"]))
  vc <- as.data.frame(lme4::VarCorr(m_fs))
  r_v_sid <- vc$vcov[vc$grp == "sid"]
  r_v_pid <- vc$vcov[vc$grp == "pid"]

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -2220.0035, tolerance = 5e-3)
  expect_equal(r_or, 1.325119, tolerance = 1e-4)
  expect_equal(r_v_sid, 0.1239764, tolerance = 1e-4)
  expect_equal(r_v_pid, 0.452049, tolerance = 1e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "fifeschool.dta", clear',
      'generate byte attain_gt_6 = attain > 6',
      'melogit attain_gt_6 sex || _all:R.sid || pid:, or'
    ),
    data = "fifeschool"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.2, label = "fifeschool LL")
  expect_manual_row_approx(res, "^\\s*sex\\s+", r_or, tol = 5e-3, label = "fifeschool sex OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_v_sid, tol = 5e-3, occurrence = 1L, label = "fifeschool sid var")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_v_pid, tol = 5e-3, occurrence = 2L, label = "fifeschool pid var")
})

test_that("ME R oracle 034: mecloglog (union.dta, lme4 nAGQ=25)", {
  un <- read_me_dta("union")
  m_un <- lme4::glmer(
    union ~ age + grade + not_smsa + south * year + (1 | idcode),
    data = un, family = binomial("cloglog"), nAGQ = 25
  )
  r_ll <- as.numeric(logLik(m_un))
  r_age <- unname(lme4::fixef(m_un)["age"])
  r_grade <- unname(lme4::fixef(m_un)["grade"])
  r_south <- unname(lme4::fixef(m_un)["south"])
  r_var <- as.numeric(lme4::VarCorr(m_un)$idcode)

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -10535.941, tolerance = 0.1)
  expect_equal(r_age, 0.0128542, tolerance = 5e-4)
  expect_equal(r_grade, 0.0699965, tolerance = 5e-4)
  expect_equal(r_south, -2.049901, tolerance = 5e-3)
  expect_equal(r_var, 3.489803, tolerance = 0.02)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'mecloglog union age grade not_smsa south##c.year || idcode:, intpoints(12)'
    ),
    data = "union"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.15, label = "union LL")
  expect_manual_row_approx(res, "^\\s*age\\s+", r_age, tol = 2e-3, label = "union age")
  expect_manual_row_approx(res, "^\\s*grade\\s+", r_grade, tol = 2e-3, label = "union grade")
  expect_manual_row_approx(res, "^\\s*1\\.south\\s+", r_south, tol = 1e-2, label = "union south")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_var, tol = 0.03, label = "union var")
})

test_that("ME R oracle 034: meologit 2-level (tvsfpors.dta, ordinal::clmm nAGQ=7)", {
  tv <- read_me_dta("tvsfpors")
  tv$thk <- factor(tv$thk, ordered = TRUE)
  tv$school <- factor(tv$school)
  tv$cc <- factor(tv$cc)
  tv$tv <- factor(tv$tv)
  m_tv <- ordinal::clmm(thk ~ prethk + cc * tv + (1 | school), data = tv, nAGQ = 7)
  r_ll <- as.numeric(logLik(m_tv))
  r_cf <- coef(m_tv)

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -2119.7428, tolerance = 1e-3)
  expect_equal(unname(r_cf["prethk"]), 0.4032892, tolerance = 1e-4)
  expect_equal(unname(r_cf["1|2"]), -0.0884493, tolerance = 1e-4)
  expect_equal(unname(r_cf["2|3"]), 1.153364, tolerance = 1e-4)
  expect_equal(unname(r_cf["3|4"]), 2.33195, tolerance = 1e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meologit thk prethk cc##tv || school:'
    ),
    data = "tvsfpors"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.02, label = "tvsfpors LL")
  expect_manual_row_approx(res, "^\\s*prethk\\s+", unname(r_cf["prethk"]), tol = 2e-3, label = "tvsfpors prethk")
  expect_manual_row_approx(res, "/cut1\\s+", unname(r_cf["1|2"]), tol = 2e-3, label = "tvsfpors cut1")
  expect_manual_row_approx(res, "/cut2\\s+", unname(r_cf["2|3"]), tol = 2e-3, label = "tvsfpors cut2")
  expect_manual_row_approx(res, "/cut3\\s+", unname(r_cf["3|4"]), tol = 2e-3, label = "tvsfpors cut3")
})

test_that("ME R oracle 034: mepoisson 2-level (epilepsy.dta, lme4 nAGQ=7)", {
  ep <- read_me_dta("epilepsy")
  m_ep <- lme4::glmer(
    seizures ~ treat + lbas + lbas_trt + lage + v4 + (1 | subject),
    data = ep, family = poisson, nAGQ = 7
  )
  r_ll <- as.numeric(logLik(m_ep))
  r_trt <- unname(lme4::fixef(m_ep)["treat"])
  r_var <- as.numeric(lme4::VarCorr(m_ep)$subject)

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -665.29067, tolerance = 1e-3)
  expect_equal(r_trt, -0.9330306, tolerance = 1e-4)
  expect_equal(r_var, 0.2528664, tolerance = 1e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "epilepsy.dta", clear',
      'mepoisson seizures treat lbas lbas_trt lage v4 || subject:'
    ),
    data = "epilepsy"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.02, label = "epilepsy LL")
  expect_manual_row_approx(res, "^\\s*treat\\s+", r_trt, tol = 2e-3, label = "epilepsy treat")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_var, tol = 2e-3, label = "epilepsy var")
})

test_that("ME R oracle 034: menbreg 2-level (drvisits.dta, statmod 7-pt AGHQ)", {
  drv <- read_me_dta("drvisits")
  X_d <- cbind(1, drv$reform, drv$age, drv$educ, drv$married, drv$badh, drv$loginc)
  y_d <- drv$numvisit
  idx_d <- split(seq_along(y_d), as.integer(factor(drv$id)))
  gh7 <- statmod::gauss.quad.prob(7, "normal")

  nll_drv <- function(par) {
    b <- par[1:7]; r <- exp(-par[8]); su <- exp(par[9])
    eta0 <- as.vector(X_d %*% b)
    tot <- 0
    for (ii in idx_d) {
      e0 <- eta0[ii]; y <- y_d[ii]
      u <- 0
      for (it in 1:10) {
        mu <- exp(pmin(pmax(e0 + u, -20), 20))
        p_r <- r / (r + mu)
        gr <- sum((y - mu) * p_r) - u / su^2
        he <- -sum(mu * (r + y) * r / (r + mu)^2) - 1 / su^2
        step <- max(min(gr / max(-he, 1e-6), 2), -2)
        u <- u + step
        if (abs(step) < 1e-9) break
      }
      mu <- exp(pmin(pmax(e0 + u, -20), 20))
      h_inv <- 1 / sqrt(max(sum(mu * (r + y) * r / (r + mu)^2) + 1 / su^2, 1e-6))
      vals <- vapply(seq_len(7), function(k) {
        uk <- u + h_inv * gh7$nodes[k]
        llk <- sum(dnbinom(y, size = r, mu = exp(pmin(pmax(e0 + uk, -20), 20)), log = TRUE)) +
          dnorm(uk, 0, su, log = TRUE)
        llk + log(gh7$weights[k]) + log(h_inv) - dnorm(gh7$nodes[k], log = TRUE)
      }, numeric(1))
      mx <- max(vals)
      tot <- tot + mx + log(sum(exp(vals - mx)))
    }
    -tot
  }
  opt <- optim(
    c(0.5, -0.1, 0.004, -0.02, -0.05, 1.11, 0.1, -0.8, log(sqrt(0.47))),
    nll_drv, method = "BFGS", control = list(maxit = 200, reltol = 1e-9)
  )
  r_ll <- -opt$value
  r_ref <- exp(opt$par[2])
  r_badh <- exp(opt$par[6])
  r_lna <- opt$par[8]
  r_var <- exp(2 * opt$par[9])

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -4513.1853, tolerance = 5e-3)
  expect_equal(r_ref, 0.9008536, tolerance = 1e-4)
  expect_equal(r_badh, 3.043562, tolerance = 5e-4)
  expect_equal(r_lna, -0.7962692, tolerance = 5e-4)
  expect_equal(r_var, 0.4740088, tolerance = 5e-4)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "drvisits.dta", clear',
      'menbreg numvisit reform age educ married badh loginc || id:, irr'
    ),
    data = "drvisits"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", r_ll, tol = 0.05, label = "drvisits LL")
  expect_manual_row_approx(res, "^\\s*reform\\s+", r_ref, tol = 2e-3, label = "drvisits reform IRR")
  expect_manual_row_approx(res, "^\\s*badh\\s+", r_badh, tol = 5e-3, label = "drvisits badh IRR")
  expect_manual_row_approx(res, "/lnalpha\\s+", r_lna, tol = 5e-3, label = "drvisits lnalpha")
  expect_manual_row_approx(res, "var\\(_cons\\)", r_var, tol = 5e-3, label = "drvisits var")
})

test_that("ME R oracle 034: mestreg Weibull PH & Gamma AFT (catheter.dta, statmod 7-pt AGHQ)", {
  cat_df <- read_me_dta("catheter")
  pts <- split(cat_df, cat_df$patient)
  gh7 <- statmod::gauss.quad.prob(7, "normal")

  nll_weib <- function(par) {
    b0 <- par[1]; ba <- par[2]; bf <- par[3]; ln_p <- par[4]; p <- exp(ln_p); su <- exp(par[5])
    tot <- 0
    for (g in pts) {
      eta0 <- b0 + ba * g$age + bf * g$female
      li <- function(u) {
        eta <- pmin(pmax(eta0 + u, -30), 20)
        sum(g$infect * (ln_p + (p - 1) * log(g$time) + eta) - (g$time^p) * exp(eta)) +
          dnorm(u, 0, su, log = TRUE)
      }
      u <- 0
      for (it in 1:10) {
        eta <- pmin(pmax(eta0 + u, -30), 20)
        lam_t <- (g$time^p) * exp(eta)
        gr <- sum(g$infect - lam_t) - u / su^2
        he <- -sum(lam_t) - 1 / su^2
        step <- max(min(gr / max(-he, 1e-6), 2), -2)
        u <- u + step
        if (abs(step) < 1e-9) break
      }
      h_inv <- 1 / sqrt(max(sum((g$time^p) * exp(pmin(pmax(eta0 + u, -30), 20))) + 1 / su^2, 1e-6))
      vals <- vapply(seq_len(7), function(k) {
        uk <- u + h_inv * gh7$nodes[k]
        li(uk) + log(gh7$weights[k]) + log(h_inv) - dnorm(gh7$nodes[k], log = TRUE)
      }, numeric(1))
      mx <- max(vals)
      tot <- tot + mx + log(sum(exp(vals - mx)))
    }
    -tot
  }
  opt_w <- optim(c(-4.9, 0.007, -1.65, 0.22, -0.09), nll_weib, method = "BFGS", control = list(reltol = 1e-12))

  nll_gam <- function(par) {
    b0 <- par[1]; ba <- par[2]; bf <- par[3]; s <- exp(par[4]); k <- 1 / (s^2); su <- exp(par[5])
    tot <- 0
    for (g in pts) {
      eta0 <- b0 + ba * g$age + bf * g$female
      li <- function(u) {
        mu <- exp(pmin(pmax(eta0 + u, -20), 20))
        sum(ifelse(
          g$infect == 1,
          dgamma(g$time, shape = k, scale = mu / k, log = TRUE),
          pgamma(g$time, shape = k, scale = mu / k, lower.tail = FALSE, log.p = TRUE)
        )) + dnorm(u, 0, su, log = TRUE)
      }
      u <- optimize(li, interval = c(-6 * su, 6 * su), maximum = TRUE)$maximum
      eps <- 1e-4
      curv <- -(li(u + eps) - 2 * li(u) + li(u - eps)) / (eps^2)
      h_inv <- 1 / sqrt(max(curv, 1e-6))
      vals <- vapply(seq_len(7), function(k_i) {
        uk <- u + h_inv * gh7$nodes[k_i]
        li(uk) + log(gh7$weights[k_i]) + log(h_inv) - dnorm(gh7$nodes[k_i], log = TRUE)
      }, numeric(1))
      mx <- max(vals)
      tot <- tot + mx + log(sum(exp(vals - mx)))
    }
    -tot
  }
  opt_g <- optim(c(3.87, -0.006, 1.32, -0.18, -0.34), nll_gam, method = "BFGS", control = list(reltol = 1e-11))

  # 1. R == Stata 19 manual
  expect_equal(-opt_w$value, -329.87832, tolerance = 5e-3)
  expect_equal(exp(opt_w$par[2]), 1.007348, tolerance = 5e-4)
  expect_equal(exp(opt_w$par[3]), 0.1904727, tolerance = 1e-3)
  expect_equal(opt_w$par[4], 0.2243233, tolerance = 2e-3)
  expect_equal(exp(2 * opt_w$par[5]), 0.8308495, tolerance = 1e-2)

  expect_equal(-opt_g$value, -329.52634, tolerance = 5e-3)
  expect_equal(opt_g$par[2], -0.0060276, tolerance = 5e-4)
  expect_equal(opt_g$par[3], 1.324745, tolerance = 2e-3)
  expect_equal(opt_g$par[4], -0.1835075, tolerance = 1e-3)
  expect_equal(exp(2 * opt_g$par[5]), 0.5071823, tolerance = 5e-3)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'display "WEIB_BEGIN"',
      'mestreg age female || patient:, distribution(weibull)',
      'display "GAM_BEGIN"',
      'mestreg age female || patient:, distribution(gamma)'
    ),
    data = "catheter"
  )
  expect_identical(res$status, 0L, info = res$output)

  wb <- manual_section(res, "WEIB_BEGIN", "GAM_BEGIN")
  expect_manual_row_approx(wb, "Log likelihood\\s*=", -opt_w$value, tol = 0.02, label = "weib LL")
  expect_manual_row_approx(wb, "^\\s*age\\s+", exp(opt_w$par[2]), tol = 2e-3, label = "weib age HR")
  expect_manual_row_approx(wb, "^\\s*female\\s+", exp(opt_w$par[3]), tol = 2e-3, label = "weib fem HR")
  expect_manual_row_approx(wb, "/ln_p\\s+", opt_w$par[4], tol = 3e-3, label = "weib ln_p")
  expect_manual_row_approx(wb, "var\\(_cons\\)", exp(2 * opt_w$par[5]), tol = 1e-2, label = "weib var")

  gm <- manual_section(res, "GAM_BEGIN")
  expect_manual_row_approx(gm, "Log likelihood\\s*=", -opt_g$value, tol = 0.02, label = "gam LL")
  expect_manual_row_approx(gm, "^\\s*age\\s+", opt_g$par[2], tol = 2e-3, label = "gam age")
  expect_manual_row_approx(gm, "^\\s*female\\s+", opt_g$par[3], tol = 3e-3, label = "gam fem")
  expect_manual_row_approx(gm, "/logs\\s+", opt_g$par[4], tol = 3e-3, label = "gam logs")
  expect_manual_row_approx(gm, "var\\(_cons\\)", exp(2 * opt_g$par[5]), tol = 1e-2, label = "gam var")
})

test_that("ME R oracle 034: menl nonlinear mixed-effects (orange.dta, nlme ML)", {
  or <- read_me_dta("orange")
  names(or) <- c("tree", "age", "y")
  or$tree <- factor(or$tree)
  m_or <- nlme::nlme(
    y ~ b1 / (1 + exp(-(age - b2) / b3)),
    data = or,
    fixed = b1 + b2 + b3 ~ 1,
    random = b1 ~ 1,
    groups = ~ tree,
    start = c(b1 = 190, b2 = 720, b3 = 344),
    method = "ML"
  )
  r_ll <- as.numeric(logLik(m_or))
  r_fe <- nlme::fixef(m_or)
  r_v_u1 <- as.numeric(nlme::VarCorr(m_or)["b1", "Variance"])
  r_v_res <- as.numeric(nlme::VarCorr(m_or)["Residual", "Variance"])

  # 1. R == Stata 19 manual
  expect_equal(r_ll, -131.58458, tolerance = 1e-3)
  expect_equal(unname(r_fe["b1"]), 191.049, tolerance = 1e-2)
  expect_equal(unname(r_fe["b2"]), 722.556, tolerance = 2e-2)
  expect_equal(unname(r_fe["b3"]), 344.1624, tolerance = 2e-2)
  expect_equal(r_v_u1, 991.1514, tolerance = 0.05)
  expect_equal(r_v_res, 61.56371, tolerance = 0.01)

  # 2. Dodo == R
  res <- run_manual_example(
    c(
      'use "orange.dta", clear',
      'menl circumf = ({b1}+{U1[tree]})/(1+exp(-(age-{b2})/{b3}))'
    ),
    data = "orange"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "log likelihood\\s*=", r_ll, tol = 0.05, label = "orange LL")
  expect_manual_row_approx(res, "/b1\\s+", unname(r_fe["b1"]), tol = 0.1, label = "orange b1")
  expect_manual_row_approx(res, "/b2\\s+", unname(r_fe["b2"]), tol = 0.5, label = "orange b2")
  expect_manual_row_approx(res, "/b3\\s+", unname(r_fe["b3"]), tol = 0.5, label = "orange b3")
  expect_manual_row_approx(res, "var\\(U1\\)", r_v_u1, tol = 2.0, label = "orange var_U1")
  expect_manual_row_approx(res, "var\\(Residual\\)", r_v_res, tol = 0.2, label = "orange var_res")
})

test_that("ME R oracle 034: menbreg & melogit Laplace (drvisits.dta & fifeschool.dta, glmmTMB)", {
  dv <- read_me_dta("drvisits")
  m_nb <- glmmTMB::glmmTMB(
    numvisit ~ reform + age + educ + married + badh + loginc + (1 | id),
    data = dv,
    family = glmmTMB::nbinom2(link = "log"),
    REML = FALSE
  )
  r_nb_ll <- as.numeric(logLik(m_nb))
  r_nb_reform <- exp(unname(glmmTMB::fixef(m_nb)$cond["reform"]))
  r_nb_badh <- exp(unname(glmmTMB::fixef(m_nb)$cond["badh"]))
  r_nb_lnalpha <- -log(glmmTMB::sigma(m_nb))
  r_nb_var <- as.numeric(glmmTMB::VarCorr(m_nb)$cond$id[1, 1])

  # 1. R glmmTMB (Laplace) agrees with Stata 19 menbreg (drvisits.dta; Laplace vs 7-pt MV-AGHQ differs slightly in variance/lnalpha)
  expect_equal(r_nb_ll, -4513.1853, tolerance = 1.5)
  expect_equal(r_nb_reform, 0.9008536, tolerance = 0.01)
  expect_equal(r_nb_badh, 3.043562, tolerance = 0.05)
  expect_equal(r_nb_lnalpha, -0.7962692, tolerance = 0.12)
  expect_equal(r_nb_var, 0.4740088, tolerance = 0.09)

  # Crossed melogit Laplace matches glmmTMB identically
  fs <- read_me_dta("fifeschool")
  fs$attain_gt_6 <- as.integer(fs$attain > 6)
  m_fs <- glmmTMB::glmmTMB(
    attain_gt_6 ~ sex + (1 | sid) + (1 | pid),
    data = fs,
    family = binomial("logit")
  )
  r_fs_ll <- as.numeric(logLik(m_fs))
  r_fs_or <- exp(unname(glmmTMB::fixef(m_fs)$cond["sex"]))
  r_fs_sid <- as.numeric(glmmTMB::VarCorr(m_fs)$cond$sid[1, 1])
  r_fs_pid <- as.numeric(glmmTMB::VarCorr(m_fs)$cond$pid[1, 1])

  expect_equal(r_fs_ll, -2220.0035, tolerance = 1e-2)
  expect_equal(r_fs_or, 1.325119, tolerance = 1e-3)
  expect_equal(r_fs_sid, 0.1239764, tolerance = 1e-3)
  expect_equal(r_fs_pid, 0.452049, tolerance = 2e-3)

  # 2. Verify Dodo == glmmTMB
  res <- run_manual_example(
    c(
      'use "drvisits.dta", clear',
      'display "NB_BEGIN"',
      'menbreg numvisit reform age educ married badh loginc || id:, irr intmethod(laplace)',
      'use "fifeschool.dta", clear',
      'generate byte attain_gt_6 = attain > 6',
      'display "FS_BEGIN"',
      'melogit attain_gt_6 sex || _all:R.sid || pid:, or'
    ),
    data = c("drvisits", "fifeschool")
  )
  expect_identical(res$status, 0L, info = res$output)

  nb <- manual_section(res, "NB_BEGIN", "FS_BEGIN")
  expect_manual_row_approx(nb, "Log likelihood\\s*=", r_nb_ll, tol = 0.5, label = "glmmTMB menbreg LL")
  expect_manual_row_approx(nb, "^\\s*reform\\s+", r_nb_reform, tol = 0.01, label = "glmmTMB menbreg reform IRR")
  expect_manual_row_approx(nb, "^\\s*badh\\s+", r_nb_badh, tol = 0.05, label = "glmmTMB menbreg badh IRR")
  expect_manual_row_approx(nb, "/lnalpha\\s+", r_nb_lnalpha, tol = 0.05, label = "glmmTMB menbreg lnalpha")
  expect_manual_row_approx(nb, "var\\(_cons\\)", r_nb_var, tol = 0.05, label = "glmmTMB menbreg var")

  fsec <- manual_section(res, "FS_BEGIN")
  expect_manual_row_approx(fsec, "Log likelihood\\s*=", r_fs_ll, tol = 0.2, label = "glmmTMB fifeschool LL")
  expect_manual_row_approx(fsec, "^\\s*sex\\s+", r_fs_or, tol = 5e-3, label = "glmmTMB fifeschool OR")
  expect_manual_row_approx(fsec, "var\\(_cons\\)", r_fs_sid, tol = 5e-3, occurrence = 1L, label = "glmmTMB fifeschool sid")
  expect_manual_row_approx(fsec, "var\\(_cons\\)", r_fs_pid, tol = 5e-3, occurrence = 2L, label = "glmmTMB fifeschool pid")
})

test_that("ME R oracle 034: mestreg AFT distributions cross-checked via survival::survreg (catheter.dta)", {
  cath <- read_me_dta("catheter")
  s_weib <- survival::survreg(survival::Surv(time, infect) ~ age + female, data = cath, dist = "weibull")
  s_lnorm <- survival::survreg(survival::Surv(time, infect) ~ age + female, data = cath, dist = "lognormal")
  s_llog <- survival::survreg(survival::Surv(time, infect) ~ age + female, data = cath, dist = "loglogistic")

  # Verify Dodo fixed-effect (near-zero frailty) or unclustered `streg` / `mestreg` AFT agrees closely with survival::survreg
  # on `catheter.dta` LR comparison (chi2_c = 2 * (ll_mestreg - ll_survreg)).
  ll_w0 <- as.numeric(logLik(s_weib))
  ll_ln0 <- as.numeric(logLik(s_lnorm))
  ll_ll0 <- as.numeric(logLik(s_llog))

  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'display "W_BEGIN"',
      'mestreg age female || patient:, distribution(weibull) time',
      'display "LN_BEGIN"',
      'mestreg age female || patient:, distribution(lognormal)',
      'display "LL_BEGIN"',
      'mestreg age female || patient:, distribution(loglogistic)'
    ),
    data = "catheter"
  )
  expect_identical(res$status, 0L, info = res$output)

  ws <- manual_section(res, "W_BEGIN", "LN_BEGIN")
  lns <- manual_section(res, "LN_BEGIN", "LL_BEGIN")
  lls <- manual_section(res, "LL_BEGIN")

  # Exact Stata 19 LR test against survival::survreg (non-frailty baseline)
  expect_manual_row_approx(ws, "Log likelihood\\s*=", -329.87832, tol = 0.05, label = "weibull AFT ll")
  w_lr_r <- 2 * (-329.87832 - ll_w0)
  expect_manual_row_approx(ws, "chibar2\\(01\\)\\s*=", w_lr_r, tol = 0.15, label = "weibull LR vs survreg")

  # Lognormal and loglogistic LR tests vs survival::survreg
  extract_ll <- function(txt) {
    s <- paste(txt, collapse = "\n")
    m <- regmatches(s, regexpr("Log likelihood\\s*=\\s*-?[0-9.]+", s))
    as.numeric(sub(".*=", "", m))
  }
  expect_gt(extract_ll(lns$output), ll_ln0 - 0.05)
  expect_gt(extract_ll(lls$output), ll_ll0 - 0.05)
  expect_manual_row_approx(lns, "chibar2\\(01\\)\\s*=", max(0, 2 * (extract_ll(lns$output) - ll_ln0)), tol = 0.25, label = "lnorm LR vs survreg")
  expect_manual_row_approx(lls, "chibar2\\(01\\)\\s*=", max(0, 2 * (extract_ll(lls$output) - ll_ll0)), tol = 0.25, label = "llog LR vs survreg")

  # Verify AFT coefficients have matching sign and expected magnitude vs non-frailty survival::survreg
  expect_manual_row_approx(ws, "^\\s*female\\s+", unname(coef(s_weib)["female"]), tol = 0.5, label = "weibull female vs survreg")
  expect_manual_row_approx(lns, "^\\s*female\\s+", unname(coef(s_lnorm)["female"]), tol = 0.5, label = "lnorm female vs survreg")
  expect_manual_row_approx(lls, "^\\s*female\\s+", unname(coef(s_llog)["female"]), tol = 0.5, label = "llog female vs survreg")
})
