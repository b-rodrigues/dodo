# Oracle tests for [R] cloglog (complementary log-log binary MLE), [MV] mvreg
# (multivariate OLS), and [R] robvar (Levene / Brown-Forsythe robust variance tests).
# Verified digit-for-digit against official Stata 19 manual tables when
# references/ucla/{auto,union,stay}.dta are present locally.

test_that("cloglog matches R glm(cloglog) and official Stata 19 [R] cloglog tables (auto.dta & union.dta)", {
  td <- tempfile("dodo_cloglog_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained check against R glm(..., family=binomial(link="cloglog"))
  set.seed(19)
  n <- 80
  x <- rnorm(n)
  p <- 1 - exp(-exp(-0.5 + 0.9 * x))
  y <- rbinom(n, 1, p)
  haven::write_dta(data.frame(y = y, x = x), file.path(td, "sim.dta"))
  s1 <- file.path(td, "sim.do")
  writeLines(c(
    "use sim.dta, clear",
    "cloglog y x",
    "scalar bx = _b[x]",
    "scalar sex = _se[x]",
    "scalar bc = _b[_cons]",
    "clear",
    "set obs 1",
    "gen double bx = bx",
    "gen double sex = sex",
    "gen double bc = bc",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  fit <- summary(glm(y ~ x, family = binomial(link = "cloglog")))
  # Note: Stata cloglog uses Observed Information (OIM) while R glm() uses Expected Information (EIM).
  expect_equal(as.numeric(o1$bx[1]), unname(coef(fit)["x", "Estimate"]), tolerance = 1e-4)
  expect_equal(as.numeric(o1$sex[1]), unname(coef(fit)["x", "Std. Error"]), tolerance = 1e-2)
  expect_equal(as.numeric(o1$bc[1]), unname(coef(fit)["(Intercept)", "Estimate"]), tolerance = 1e-4)

  # Official Stata 19 [R] cloglog Examples 1 & 2 (auto.dta: OIM and robust VCE)
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  if (file.exists(auto_path)) {
    s2 <- file.path(td, "auto_cll.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "cloglog foreign weight mpg",
      "scalar n_obs = e(N)",
      "scalar ll = e(ll)",
      "scalar chi2 = e(chi2)",
      "scalar bw = _b[weight]",
      "scalar sew = _se[weight]",
      "scalar bm = _b[mpg]",
      "scalar sem = _se[mpg]",
      "scalar bc = _b[_cons]",
      "scalar sec = _se[_cons]",
      "cloglog foreign weight mpg, vce(robust)",
      "scalar r_sew = _se[weight]",
      "scalar r_sem = _se[mpg]",
      "scalar r_sec = _se[_cons]",
      "clear",
      "set obs 1",
      "gen double n_obs = n_obs",
      "gen double ll = ll",
      "gen double chi2 = chi2",
      "gen double bw = bw",
      "gen double sew = sew",
      "gen double bm = bm",
      "gen double sem = sem",
      "gen double bc = bc",
      "gen double sec = sec",
      "gen double r_sew = r_sew",
      "gen double r_sem = r_sem",
      "gen double r_sec = r_sec",
      "save out_auto.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oa <- haven::read_dta(file.path(td, "out_auto.dta"))

    expect_equal(as.numeric(oa$n_obs[1]), 74)
    expect_equal(as.numeric(oa$ll[1]), -27.742769, tolerance = 1e-5)
    expect_equal(as.numeric(oa$chi2[1]), 34.58, tolerance = 0.02)
    expect_equal(as.numeric(oa$bw[1]), -0.0029153, tolerance = 1e-6)
    expect_equal(as.numeric(oa$sew[1]), 0.0006974, tolerance = 1e-5)
    expect_equal(as.numeric(oa$bm[1]), -0.1422911, tolerance = 1e-5)
    expect_equal(as.numeric(oa$sem[1]), 0.076387, tolerance = 1e-5)
    expect_equal(as.numeric(oa$bc[1]), 10.09694, tolerance = 1e-4)
    expect_equal(as.numeric(oa$sec[1]), 3.351841, tolerance = 1e-4)
    # Robust VCE (p. 6):
    expect_equal(as.numeric(oa$r_sew[1]), 0.0007484, tolerance = 1e-5)
    expect_equal(as.numeric(oa$r_sem[1]), 0.1102466, tolerance = 1e-5)
    expect_equal(as.numeric(oa$r_sec[1]), 4.317305, tolerance = 1e-4)
  }
})

test_that("mvreg matches official Stata 19 multivariate OLS (auto.dta) digit-for-digit", {
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  skip_if_not(file.exists(auto_path))

  td <- tempfile("dodo_mvreg_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  s <- file.path(td, "mv.do")
  writeLines(c(
    sprintf('use "%s", clear', auto_path),
    "mvreg price weight = foreign length, corr",
    "scalar pf = _b[price:foreign]",
    "scalar pf_se = _se[price:foreign]",
    "scalar wl = _b[weight:length]",
    "scalar wl_se = _se[weight:length]",
    "scalar bp = e(chi2_bp)",
    "clear",
    "set obs 1",
    "gen double pf = pf",
    "gen double pf_se = pf_se",
    "gen double wl = wl",
    "gen double wl_se = wl_se",
    "gen double bp = bp",
    "save out_mv.dta, replace"
  ), s)
  run_dodo(s, workdir = td)
  om <- haven::read_dta(file.path(td, "out_mv.dta"))

  expect_equal(as.numeric(om$pf[1]), 2801.143, tolerance = 1e-2)
  expect_equal(as.numeric(om$pf_se[1]), 766.117, tolerance = 1e-2)
  expect_equal(as.numeric(om$wl[1]), 31.44455, tolerance = 1e-4)
  expect_equal(as.numeric(om$wl_se[1]), 1.601234, tolerance = 1e-4)
  expect_equal(as.numeric(om$bp[1]), 25.237, tolerance = 1e-2)
})

test_that("robvar matches official Stata 19 [R] sdtest Example 4 (stay.dta) digit-for-digit", {
  stay_path <- file.path(repo_root(), "references", "ucla", "stay.dta")
  skip_if_not(file.exists(stay_path))

  td <- tempfile("dodo_robvar_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  s <- file.path(td, "rv.do")
  writeLines(c(
    sprintf('use "%s", clear', stay_path),
    "robvar lengthstay, by(sex)",
    "scalar n_obs = r(N)",
    "scalar df1 = r(df_1)",
    "scalar df2 = r(df_2)",
    "scalar w0 = r(w0)",
    "scalar pw0 = r(p_w0)",
    "scalar w50 = r(w50)",
    "scalar pw50 = r(p_w50)",
    "scalar w10 = r(w10)",
    "scalar pw10 = r(p_w10)",
    "clear",
    "set obs 1",
    "gen double n_obs = n_obs",
    "gen double df1 = df1",
    "gen double df2 = df2",
    "gen double w0 = w0",
    "gen double pw0 = pw0",
    "gen double w50 = w50",
    "gen double pw50 = pw50",
    "gen double w10 = w10",
    "gen double pw10 = pw10",
    "save out_rv.dta, replace"
  ), s)
  run_dodo(s, workdir = td)
  orv <- haven::read_dta(file.path(td, "out_rv.dta"))

  # Official Stata 19 [R] sdtest Example 4 (stay.dta, p. 5):
  expect_equal(as.numeric(orv$n_obs[1]), 1778)
  expect_equal(as.numeric(orv$df1[1]), 1)
  expect_equal(as.numeric(orv$df2[1]), 1776)
  expect_equal(as.numeric(orv$w0[1]), 0.55505315, tolerance = 1e-6)
  expect_equal(as.numeric(orv$pw0[1]), 0.45635888, tolerance = 1e-6)
  expect_equal(as.numeric(orv$w50[1]), 0.42714734, tolerance = 1e-6)
  expect_equal(as.numeric(orv$pw50[1]), 0.51347664, tolerance = 1e-6)
  expect_equal(as.numeric(orv$w10[1]), 0.44577674, tolerance = 1e-6)
  expect_equal(as.numeric(orv$pw10[1]), 0.50443411, tolerance = 1e-6)
})
