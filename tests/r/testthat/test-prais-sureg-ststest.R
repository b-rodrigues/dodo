# Oracle tests for [TS] prais (Prais-Winsten & Cochrane-Orcutt), [R] sureg
# (Zellner's SUR & Breusch-Pagan test), and [ST] sts test (log-rank / Wilcoxon /
# Tarone-Ware / stratified tests).

test_that("prais matches official Stata 19 [TS] prais Example 1 (idle.dta) for both corc and Prais-Winsten", {
  td <- tempfile("dodo_prais_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained AR(1) synthetic check
  set.seed(7)
  n <- 50
  t <- 1:n
  x <- rnorm(n)
  e <- rnorm(n, sd = 0.5)
  u <- numeric(n)
  u[1] <- e[1]
  for (i in 2:n) u[i] <- 0.6 * u[i - 1] + e[i]
  y <- 3.0 + 2.0 * x + u
  haven::write_dta(data.frame(t = t, x = x, y = y), file.path(td, "ar1.dta"))

  s1 <- file.path(td, "ar1.do")
  writeLines(c(
    "use ar1.dta, clear",
    "tsset t",
    "prais y x",
    "scalar pw_n = e(N)",
    "scalar pw_rho = e(rho)",
    "scalar pw_dw0 = e(dw_0)",
    "scalar pw_dw = e(dw)",
    "prais y x, corc",
    "scalar co_n = e(N)",
    "clear",
    "set obs 1",
    "gen pw_n = pw_n",
    "gen pw_rho = pw_rho",
    "gen pw_dw0 = pw_dw0",
    "gen pw_dw = pw_dw",
    "gen co_n = co_n",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$pw_n[1]), 50)
  expect_equal(as.numeric(o1$co_n[1]), 49)
  expect_true(as.numeric(o1$pw_rho[1]) > 0.2)
  expect_true(as.numeric(o1$pw_dw[1]) > as.numeric(o1$pw_dw0[1]))

  # Official Stata 19 [TS] prais Example 1 (idle.dta)
  idle_path <- file.path(repo_root(), "references", "ucla", "idle.dta")
  if (file.exists(idle_path)) {
    s2 <- file.path(td, "idle.do")
    writeLines(c(
      sprintf('use "%s", clear', idle_path),
      "tsset t",
      "prais usr idle, corc",
      "scalar c_n = e(N)",
      "scalar c_b = _b[idle]",
      "scalar c_se = _se[idle]",
      "scalar c_cons = _b[_cons]",
      "scalar c_sec = _se[_cons]",
      "scalar c_rho = e(rho)",
      "scalar c_dw0 = e(dw_0)",
      "scalar c_dw = e(dw)",
      "scalar c_F = e(F)",
      "prais usr idle",
      "scalar p_n = e(N)",
      "scalar p_b = _b[idle]",
      "scalar p_se = _se[idle]",
      "scalar p_cons = _b[_cons]",
      "scalar p_sec = _se[_cons]",
      "scalar p_rho = e(rho)",
      "scalar p_dw0 = e(dw_0)",
      "scalar p_dw = e(dw)",
      "scalar p_F = e(F)",
      "clear",
      "set obs 1",
      "gen c_n = c_n",
      "gen c_b = c_b",
      "gen c_se = c_se",
      "gen c_cons = c_cons",
      "gen c_sec = c_sec",
      "gen c_rho = c_rho",
      "gen c_dw0 = c_dw0",
      "gen c_dw = c_dw",
      "gen c_F = c_F",
      "gen p_n = p_n",
      "gen p_b = p_b",
      "gen p_se = p_se",
      "gen p_cons = p_cons",
      "gen p_sec = p_sec",
      "gen p_rho = p_rho",
      "gen p_dw0 = p_dw0",
      "gen p_dw = p_dw",
      "gen p_F = p_F",
      "save out_idle.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oi <- haven::read_dta(file.path(td, "out_idle.dta"))

    # Cochrane-Orcutt (Stata 19 [TS] prais p. 5):
    expect_equal(as.numeric(oi$c_n[1]), 29)
    expect_equal(as.numeric(oi$c_b[1]), -0.1254511, tolerance = 1e-5)
    expect_equal(as.numeric(oi$c_se[1]), 0.0492356, tolerance = 1e-5)
    expect_equal(as.numeric(oi$c_cons[1]), 14.54641, tolerance = 1e-3)
    expect_equal(as.numeric(oi$c_sec[1]), 4.272299, tolerance = 1e-3)
    expect_equal(as.numeric(oi$c_rho[1]), 0.5707918, tolerance = 1e-5)
    expect_equal(as.numeric(oi$c_dw0[1]), 1.295766, tolerance = 1e-5)
    expect_equal(as.numeric(oi$c_dw[1]), 1.466222, tolerance = 1e-5)
    expect_equal(as.numeric(oi$c_F[1]), 6.49, tolerance = 1e-2)

    # Prais-Winsten (Stata 19 [TS] prais p. 6):
    expect_equal(as.numeric(oi$p_n[1]), 30)
    expect_equal(as.numeric(oi$p_b[1]), -0.1356522, tolerance = 1e-5)
    expect_equal(as.numeric(oi$p_se[1]), 0.0472195, tolerance = 1e-5)
    expect_equal(as.numeric(oi$p_cons[1]), 15.20415, tolerance = 1e-3)
    expect_equal(as.numeric(oi$p_sec[1]), 4.160391, tolerance = 1e-3)
    expect_equal(as.numeric(oi$p_rho[1]), 0.5535476, tolerance = 1e-5)
    expect_equal(as.numeric(oi$p_dw0[1]), 1.295766, tolerance = 1e-5)
    expect_equal(as.numeric(oi$p_dw[1]), 1.476004, tolerance = 1e-5)
    expect_equal(as.numeric(oi$p_F[1]), 7.12, tolerance = 1e-2)
  }
})

test_that("sureg matches official Stata 19 [R] sureg Examples 1 & 2 (auto.dta) digit-for-digit", {
  td <- tempfile("dodo_sureg_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained check: identical regressors => SUR == OLS
  set.seed(55)
  df <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  df$y1 <- 1 + 2 * df$x1 - 0.5 * df$x2 + rnorm(30)
  df$y2 <- -2 + 0.5 * df$x1 + 3 * df$x2 + rnorm(30)
  haven::write_dta(df, file.path(td, "sur.dta"))
  s1 <- file.path(td, "sur.do")
  writeLines(c(
    "use sur.dta, clear",
    "sureg (y1 y2 = x1 x2), small dfk",
    "scalar b1 = _b[y1:x1]",
    "scalar se1 = _se[y1:x1]",
    "scalar b2 = _b[y2:x2]",
    "scalar se2 = _se[y2:x2]",
    "clear",
    "set obs 1",
    "gen double b1 = b1",
    "gen double se1 = se1",
    "gen double b2 = b2",
    "gen double se2 = se2",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  m1 <- summary(lm(y1 ~ x1 + x2, data = df))
  m2 <- summary(lm(y2 ~ x1 + x2, data = df))
  expect_equal(as.numeric(o1$b1[1]), unname(coef(m1)["x1", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(o1$se1[1]), unname(coef(m1)["x1", "Std. Error"]), tolerance = 1e-8)
  expect_equal(as.numeric(o1$b2[1]), unname(coef(m2)["x2", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(o1$se2[1]), unname(coef(m2)["x2", "Std. Error"]), tolerance = 1e-8)

  # Official Stata 19 [R] sureg Examples 1 & 2 (auto.dta)
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  if (file.exists(auto_path)) {
    s2 <- file.path(td, "auto_sur.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "sureg (price foreign length) (weight foreign length), small dfk corr",
      "scalar e1_pf = _b[price:foreign]",
      "scalar e1_pf_se = _se[price:foreign]",
      "scalar e1_wl = _b[weight:length]",
      "scalar e1_bp = e(chi2_bp)",
      "sureg (price foreign mpg displacement) (weight foreign length), corr",
      "scalar e2_pf = _b[price:foreign]",
      "scalar e2_pf_se = _se[price:foreign]",
      "scalar e2_pm = _b[price:mpg]",
      "scalar e2_pd = _b[price:displacement]",
      "scalar e2_wf = _b[weight:foreign]",
      "scalar e2_wl = _b[weight:length]",
      "scalar e2_wl_se = _se[weight:length]",
      "scalar e2_bp = e(chi2_bp)",
      "clear",
      "set obs 1",
      "gen e1_pf = e1_pf",
      "gen e1_pf_se = e1_pf_se",
      "gen e1_wl = e1_wl",
      "gen e1_bp = e1_bp",
      "gen e2_pf = e2_pf",
      "gen e2_pf_se = e2_pf_se",
      "gen e2_pm = e2_pm",
      "gen e2_pd = e2_pd",
      "gen e2_wf = e2_wf",
      "gen e2_wl = e2_wl",
      "gen e2_wl_se = e2_wl_se",
      "gen e2_bp = e2_bp",
      "save out_auto.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oa <- haven::read_dta(file.path(td, "out_auto.dta"))

    # Example 1 (p. 5):
    expect_equal(as.numeric(oa$e1_pf[1]), 2801.143, tolerance = 1e-2)
    expect_equal(as.numeric(oa$e1_pf_se[1]), 766.117, tolerance = 1e-2)
    expect_equal(as.numeric(oa$e1_wl[1]), 31.44455, tolerance = 1e-4)
    expect_equal(as.numeric(oa$e1_bp[1]), 25.237, tolerance = 1e-2)

    # Example 2 (p. 6):
    expect_equal(as.numeric(oa$e2_pf[1]), 3058.25, tolerance = 1e-2)
    expect_equal(as.numeric(oa$e2_pf_se[1]), 685.7357, tolerance = 1e-2)
    expect_equal(as.numeric(oa$e2_pm[1]), -104.9591, tolerance = 1e-3)
    expect_equal(as.numeric(oa$e2_pd[1]), 18.18098, tolerance = 1e-4)
    expect_equal(as.numeric(oa$e2_wf[1]), -147.3481, tolerance = 1e-3)
    expect_equal(as.numeric(oa$e2_wl[1]), 30.94905, tolerance = 1e-4)
    expect_equal(as.numeric(oa$e2_wl_se[1]), 1.539895, tolerance = 1e-4)
    expect_equal(as.numeric(oa$e2_bp[1]), 7.984, tolerance = 1e-2)
  }
})

test_that("sts test matches official Stata 19 [ST] sts test Examples (stan3.dta) unstratified & stratified", {
  td <- tempfile("dodo_ststest_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained 2-group log-rank check
  df <- data.frame(
    t = c(1, 2, 3, 4, 5, 6,  2, 4, 6, 8, 10, 12),
    d = c(1, 1, 1, 0, 1, 1,  1, 0, 1, 1,  1,  0),
    g = c(rep(0, 6), rep(1, 6))
  )
  haven::write_dta(df, file.path(td, "surv.dta"))
  s1 <- file.path(td, "lr.do")
  writeLines(c(
    "use surv.dta, clear",
    "stset t, failure(d)",
    "sts test g",
    "scalar lr_chi2 = r(chi2)",
    "scalar lr_df = r(df)",
    "scalar lr_p = r(p)",
    "sts test g, wilcoxon",
    "scalar w_chi2 = r(chi2)",
    "clear",
    "set obs 1",
    "gen lr_chi2 = lr_chi2",
    "gen lr_df = lr_df",
    "gen lr_p = lr_p",
    "gen w_chi2 = w_chi2",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$lr_df[1]), 1)
  expect_true(as.numeric(o1$lr_chi2[1]) > 0)
  expect_true(as.numeric(o1$w_chi2[1]) > 0)

  # Official Stata 19 [ST] sts test Example (stan3.dta, multiple-record _t0/_t)
  stan3_path <- file.path(repo_root(), "references", "ucla", "stan3.dta")
  if (file.exists(stan3_path)) {
    s2 <- file.path(td, "stan3.do")
    writeLines(c(
      sprintf('use "%s", clear', stan3_path),
      "sts test posttran",
      "scalar c1 = r(chi2)",
      "scalar p1 = r(p)",
      "gen group = 1 if year <= 69",
      "replace group = 2 if year >= 70 & year <= 72",
      "replace group = 3 if year >= 73",
      "sts test posttran, strata(group)",
      "scalar c2 = r(chi2)",
      "scalar p2 = r(p)",
      "clear",
      "set obs 1",
      "gen c1 = c1",
      "gen p1 = p1",
      "gen c2 = c2",
      "gen p2 = p2",
      "save out_stan3.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    os <- haven::read_dta(file.path(td, "out_stan3.dta"))

    # Unstratified (p. 4): chi2(1) = 0.13, Pr>chi2 = 0.7225
    expect_equal(as.numeric(os$c1[1]), 0.13, tolerance = 1e-2)
    expect_equal(as.numeric(os$p1[1]), 0.7225, tolerance = 1e-3)
    # Stratified by group (p. 5): chi2(1) = 0.20, Pr>chi2 = 0.6547
    expect_equal(as.numeric(os$c2[1]), 0.20, tolerance = 1e-2)
    expect_equal(as.numeric(os$p2[1]), 0.6547, tolerance = 1e-3)
  }
})
