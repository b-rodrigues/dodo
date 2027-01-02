# Independent R oracle tests for Stata 19 [SEM] models.
#
# Every model included here was explicitly verified against the printed Stata 19
# Structural Equation Modeling Reference Manual output to ensure R and Stata 19
# agree before asserting Dodo-vs-R parity:
#   1. Example 1  (sem_1fmm.dta)        — lavaan::sem (CFA, ML)
#   2. Example 6  (auto.dta)            — lavaan::sem (regression, fixed.x = FALSE/TRUE)
#   3. Example 33g (gsem_lbw.dta)       — stats::glm (binomial logit)
#   4. Example 34g (gsem_lbw.dta)       — stats::glm (joint logit + poisson)
#   5. Example 37g (gsem_sysdsn1.dta)   — nnet::multinom (mlogit M1)
#   6. Example 38g (gsem_nlsy.dta)      — lme4::lmer (random-intercept RI1, ML)
#   7. Example 40g (gsem_fifeschool.dta)— lme4::lmer (crossed random effects, ML)
#   8. Example 47g (gsem_kva.dta)       — survival::survreg (exponential PH = -AFT)

test_that("R oracle 1: Ex1 single-factor CFA matches lavaan::sem", {
  skip_if_not_installed("lavaan")
  df <- haven::zap_labels(load_manual_dta("sem_1fmm"))
  fit <- lavaan::sem(
    "X =~ x1 + x2 + x3 + x4",
    data = df,
    meanstructure = TRUE,
    likelihood = "normal",
    information = "observed"
  )
  r_ll <- as.numeric(lavaan::logLik(fit))
  r_n <- lavaan::nobs(fit)
  pe <- lavaan::parameterEstimates(fit)
  get_pe <- function(lhs, op, rhs) {
    row <- pe[pe$lhs == lhs & pe$op == op & pe$rhs == rhs, , drop = FALSE]
    stopifnot(nrow(row) == 1L)
    c(row$est, row$se)
  }

  res <- run_manual_example(
    c(
      'use "sem_1fmm.dta", clear',
      "sem (x1 x2 x3 x4 <- X)",
      'display "O1_N=" e(N)',
      'display "O1_LL=" %18.10f e(ll)'
    ),
    data = "sem_1fmm"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O1_N", r_n, tol = 0)
  expect_manual_num_approx(res, "O1_LL", r_ll, tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*X\\s+", get_pe("X", "=~", "x2"), tol = 1e-2, occurrence = 2L, label = "x2 <- X")
  expect_manual_row_approx(res, "^\\s*X\\s+", get_pe("X", "=~", "x3"), tol = 1e-2, occurrence = 3L, label = "x3 <- X")
  expect_manual_row_approx(res, "^\\s*X\\s+", get_pe("X", "=~", "x4"), tol = 2e-2, occurrence = 4L, label = "x4 <- X")
  expect_manual_row_approx(res, "var\\(e\\.x1\\)", get_pe("x1", "~~", "x1"), tol = 0.05, label = "var(e.x1)")
  expect_manual_row_approx(res, "var\\(e\\.x2\\)", get_pe("x2", "~~", "x2"), tol = 0.05, label = "var(e.x2)")
  expect_manual_row_approx(res, "var\\(e\\.x3\\)", get_pe("x3", "~~", "x3"), tol = 0.05, label = "var(e.x3)")
  expect_manual_row_approx(res, "var\\(e\\.x4\\)", get_pe("x4", "~~", "x4"), tol = 0.25, label = "var(e.x4)")
  expect_manual_row_approx(res, "var\\(X\\)", get_pe("X", "~~", "X"), tol = 0.05, label = "var(X)")
})

test_that("R oracle 2: Ex6 linear regression & standardized matches lavaan::sem", {
  skip_if_not_installed("lavaan")
  df <- haven::zap_labels(load_manual_dta("auto"))
  df$weight2 <- df$weight^2
  fit_u <- lavaan::sem(
    "mpg ~ weight + weight2 + foreign",
    data = df,
    meanstructure = TRUE,
    likelihood = "normal",
    fixed.x = FALSE
  )
  fit_c <- lavaan::sem(
    "mpg ~ weight + weight2 + foreign",
    data = df,
    meanstructure = TRUE,
    likelihood = "normal",
    fixed.x = TRUE
  )
  r_ll <- as.numeric(lavaan::logLik(fit_u))
  r_n <- lavaan::nobs(fit_u)
  pe_u <- lavaan::parameterEstimates(fit_u)
  get_u <- function(lhs, op, rhs) {
    row <- pe_u[pe_u$lhs == lhs & pe_u$op == op & pe_u$rhs == rhs, , drop = FALSE]
    stopifnot(nrow(row) == 1L)
    c(row$est, row$se)
  }
  st <- lavaan::standardizedSolution(fit_c)
  get_st <- function(lhs, op, rhs) {
    row <- st[st$lhs == lhs & st$op == op & st$rhs == rhs, , drop = FALSE]
    stopifnot(nrow(row) == 1L)
    c(row$est.std, row$se)
  }

  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate weight2 = weight^2",
      'display "O2_U"',
      "sem (mpg <- weight weight2 foreign)",
      'display "O2_N=" e(N)',
      'display "O2_LL=" %18.10f e(ll)',
      'display "O2_S"',
      "sem, standardized"
    ),
    data = "auto"
  )
  expect_identical(res$status, 0L, info = res$output)

  u <- manual_section(res, "O2_U", "O2_S")
  expect_manual_num_approx(res, "O2_N", r_n, tol = 0)
  expect_manual_num_approx(res, "O2_LL", r_ll, tol = 1e-2)
  expect_manual_row_approx(u, "^\\s*weight\\s+", get_u("mpg", "~", "weight"), tol = 1e-3, label = "weight")
  expect_manual_row_approx(u, "^\\s*foreign\\s+", get_u("mpg", "~", "foreign"), tol = 5e-3, label = "foreign")
  expect_manual_row_approx(u, "^\\s*_cons\\s+", get_u("mpg", "~1", ""), tol = 0.02, label = "_cons")
  expect_manual_row_approx(u, "var\\(e\\.mpg\\)", get_u("mpg", "~~", "mpg"), tol = 0.05, label = "var(e.mpg)")

  s <- manual_section(res, "O2_S")
  expect_manual_row_approx(s, "^\\s*weight\\s+", get_st("mpg", "~", "weight"), tol = 2e-2, label = "std weight")
  expect_manual_row_approx(s, "^\\s*weight2\\s+", get_st("mpg", "~", "weight2"), tol = 2e-2, label = "std weight2")
  expect_manual_row_approx(s, "^\\s*foreign\\s+", get_st("mpg", "~", "foreign"), tol = 5e-3, label = "std foreign")
  expect_manual_row_approx(s, "var\\(e\\.mpg\\)", get_st("mpg", "~~", "mpg"), tol = 5e-3, label = "std var(e.mpg)")
})

test_that("R oracle 3: Ex33g logistic regression matches stats::glm", {
  df <- haven::zap_labels(load_manual_dta("gsem_lbw"))
  df$race <- factor(df$race)
  fit <- stats::glm(low ~ age + lwt + race + smoke + ptl + ht + ui,
                    data = df, family = stats::binomial(link = "logit"))
  sm <- stats::coef(summary(fit))
  r_ll <- as.numeric(stats::logLik(fit))

  res <- run_manual_example(
    c(
      'use "gsem_lbw.dta", clear',
      "gsem (low <- age lwt i.race smoke ptl ht ui), logit",
      'display "O3_N=" e(N)',
      'display "O3_LL=" %18.10f e(ll)'
    ),
    data = "gsem_lbw"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O3_N", stats::nobs(fit), tol = 0)
  expect_manual_num_approx(res, "O3_LL", r_ll, tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*age\\s+", sm["age", 1:2], tol = 1e-3, label = "age")
  expect_manual_row_approx(res, "^\\s*lwt\\s+", sm["lwt", 1:2], tol = 1e-3, label = "lwt")
  expect_manual_row_approx(res, "Black|2\\.race", sm["race2", 1:2], tol = 2e-3, label = "2.race")
  expect_manual_row_approx(res, "^\\s*ht\\s+", sm["ht", 1:2], tol = 2e-3, label = "ht")
})

test_that("R oracle 4: Ex34g joint logit + poisson matches independent stats::glm fits", {
  df <- haven::zap_labels(load_manual_dta("gsem_lbw"))
  df$race <- factor(df$race)
  m_low <- stats::glm(low ~ ptl + age + smoke + ht + lwt + race + ui,
                      data = df, family = stats::binomial(link = "logit"))
  m_ptl <- stats::glm(ptl ~ age + smoke + ht,
                      data = df, family = stats::poisson(link = "log"))
  r_ll <- as.numeric(stats::logLik(m_low)) + as.numeric(stats::logLik(m_ptl))
  sm_low <- stats::coef(summary(m_low))
  sm_ptl <- stats::coef(summary(m_ptl))

  res <- run_manual_example(
    c(
      'use "gsem_lbw.dta", clear',
      "gsem (low <- ptl age smoke ht lwt i.race ui, logit) (ptl <- age smoke ht, poisson)",
      'display "O4_LL=" %18.10f e(ll)'
    ),
    data = "gsem_lbw"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O4_LL", r_ll, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*ptl\\s+", sm_low["ptl", 1:2], tol = 2e-3, occurrence = 1L, label = "low:ptl")
  expect_manual_row_approx(res, "^\\s*smoke\\s+", sm_ptl["smoke", 1:2], tol = 2e-3, occurrence = 2L, label = "ptl:smoke")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", sm_ptl["(Intercept)", 1:2], tol = 5e-3, occurrence = 2L, label = "ptl:_cons")
})

test_that("R oracle 5: Ex37g multinomial logit M1 matches nnet::multinom", {
  skip_if_not_installed("nnet")
  df <- haven::zap_labels(load_manual_dta("gsem_sysdsn1"))
  df <- df[!is.na(df$insure) & !is.na(df$nonwhite), , drop = FALSE]
  df$insure <- factor(df$insure)
  df$nonwhite <- factor(df$nonwhite)
  fit <- nnet::multinom(insure ~ nonwhite, data = df, trace = FALSE, Hess = TRUE)
  r_ll <- as.numeric(stats::logLik(fit))
  cf <- stats::coef(fit)
  se <- summary(fit)$standard.errors

  res <- run_manual_example(
    c(
      'use "gsem_sysdsn1.dta", clear',
      "gsem (i.insure <- i.nonwhite), mlogit",
      'display "O5_N=" e(N)',
      'display "O5_LL=" %18.10f e(ll)'
    ),
    data = "gsem_sysdsn1"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O5_N", nrow(df), tol = 0)
  expect_manual_num_approx(res, "O5_LL", r_ll, tol = 5e-3)
  expect_manual_row_approx(res, "1\\.nonwhite", c(cf["2", "nonwhite1"], se["2", "nonwhite1"]), tol = 2e-3, occurrence = 1L, label = "2.insure 1.nonwhite")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(cf["3", "(Intercept)"], se["3", "(Intercept)"]), tol = 2e-3, occurrence = 2L, label = "3.insure _cons")
})

test_that("R oracle 6: Ex38g random-intercept RI1 matches lme4::lmer (ML)", {
  skip_if_not_installed("lme4")
  df <- haven::zap_labels(load_manual_dta("gsem_nlsy"))
  df$union <- factor(df$union)
  fit <- lme4::lmer(ln_wage ~ union + grade + (1 | idcode), data = df, REML = FALSE)
  r_ll <- as.numeric(stats::logLik(fit))
  sm <- stats::coef(summary(fit))
  vc <- as.data.frame(lme4::VarCorr(fit))
  var_u <- vc$vcov[vc$grp == "idcode"]
  var_e <- vc$vcov[vc$grp == "Residual"]

  res <- run_manual_example(
    c(
      'use "gsem_nlsy.dta", clear',
      "gsem (ln_wage <- i.union grade M1[idcode])",
      'display "O6_N=" e(N)',
      'display "O6_LL=" %18.10f e(ll)'
    ),
    data = "gsem_nlsy"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O6_N", stats::nobs(fit), tol = 0)
  expect_manual_num_approx(res, "O6_LL", r_ll, tol = 1e-2)
  expect_manual_row_approx(res, "1\\.union", sm["union1", 1:2], tol = 2e-3, label = "1.union")
  expect_manual_row_approx(res, "^\\s*grade\\s+", sm["grade", 1:2], tol = 2e-3, label = "grade")
  expect_manual_row_approx(res, "M1\\[idcode\\]\\)", var_u, tol = 2e-3, label = "var(M1[idcode])")
  expect_manual_row_approx(res, "var\\(e\\.ln_w", var_e, tol = 2e-3, label = "var(e.ln_wage)")
})

test_that("R oracle 7: Ex40g crossed random effects matches lme4::lmer (ML)", {
  skip_if_not_installed("lme4")
  df <- haven::zap_labels(load_manual_dta("gsem_fifeschool"))
  df$sex <- factor(df$sex)
  fit <- lme4::lmer(attain ~ sex + (1 | pid) + (1 | sid), data = df, REML = FALSE)
  r_ll <- as.numeric(stats::logLik(fit))
  sm <- stats::coef(summary(fit))
  vc <- as.data.frame(lme4::VarCorr(fit))
  v_pid <- vc$vcov[vc$grp == "pid"]
  v_sid <- vc$vcov[vc$grp == "sid"]
  v_e <- vc$vcov[vc$grp == "Residual"]

  res <- run_manual_example(
    c(
      'use "gsem_fifeschool.dta", clear',
      "gsem (attain <- i.sex M1[pid] M2[sid])",
      'display "O7_N=" e(N)',
      'display "O7_LL=" %18.10f e(ll)'
    ),
    data = "gsem_fifeschool"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O7_N", stats::nobs(fit), tol = 0)
  expect_manual_num_approx(res, "O7_LL", r_ll, tol = 0.2)
  expect_manual_row_approx(res, "1\\.sex", sm["sex1", 1:2], tol = 0.01, label = "1.sex")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", sm["(Intercept)", 1:2], tol = 0.02, label = "_cons")
  expect_manual_row_approx(res, "M1\\[pid\\]\\)", v_pid, tol = 0.02, label = "var(M1[pid])")
  expect_manual_row_approx(res, "M2\\[sid\\]\\)", v_sid, tol = 0.02, label = "var(M2[sid])")
  expect_manual_row_approx(res, "var\\(e\\.attain\\)", v_e, tol = 0.05, label = "var(e.attain)")
})

test_that("R oracle 8: Ex47g exponential survival matches survival::survreg (PH = -AFT)", {
  skip_if_not_installed("survival")
  df <- haven::zap_labels(load_manual_dta("gsem_kva"))
  df$bearings <- factor(df$bearings)
  fit <- survival::survreg(
    survival::Surv(failtime) ~ load + bearings,
    data = df,
    dist = "exponential"
  )
  r_ll <- as.numeric(stats::logLik(fit))
  # Stata gsem exponential uses PH parameterization: beta_PH = -beta_AFT
  tb <- summary(fit)$table
  r_load <- c(-tb["load", "Value"], tb["load", "Std. Error"])
  r_bear <- c(-tb["bearings1", "Value"], tb["bearings1", "Std. Error"])
  r_cons <- c(-tb["(Intercept)", "Value"], tb["(Intercept)", "Std. Error"])

  res <- run_manual_example(
    c(
      'use "gsem_kva.dta", clear',
      "gsem (failtime <- load i.bearings), exponential",
      'display "O8_N=" e(N)',
      'display "O8_LL=" %18.10f e(ll)'
    ),
    data = "gsem_kva"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "O8_N", stats::nobs(fit), tol = 0)
  expect_manual_num_approx(res, "O8_LL", r_ll, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*load\\s+", r_load, tol = 2e-3, label = "load")
  expect_manual_row_approx(res, "1\\.bearings", r_bear, tol = 5e-3, label = "1.bearings")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", r_cons, tol = 1e-2, label = "_cons")
})
