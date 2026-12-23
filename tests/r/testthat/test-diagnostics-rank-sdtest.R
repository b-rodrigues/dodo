# Oracle tests for [R] estat vif, [R] estat dwatson, [R] estat bgodfrey,
# [R] spearman, [R] ktau, and [R] sdtest.

test_that("estat vif, estat dwatson, and estat bgodfrey match R and official Stata 19 tables (qsales.dta)", {
  td <- tempfile("dodo_diag_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained VIF check against exact 1 / (1 - R_j^2)
  set.seed(11)
  n <- 50
  x1 <- rnorm(n)
  x2 <- 0.8 * x1 + rnorm(n, sd = 0.6)
  x3 <- rnorm(n)
  y <- 1 + 2 * x1 - x2 + 0.5 * x3 + rnorm(n)
  haven::write_dta(data.frame(t = 1:n, y = y, x1 = x1, x2 = x2, x3 = x3), file.path(td, "vif.dta"))

  s1 <- file.path(td, "vif.do")
  writeLines(c(
    "use vif.dta, clear",
    "tsset t",
    "regress y x1 x2 x3",
    "estat vif",
    "scalar v1 = r(vif_1)",
    "scalar v2 = r(vif_2)",
    "scalar v3 = r(vif_3)",
    "estat dwatson",
    "scalar dw = r(dw)",
    "estat bgodfrey, lags(1)",
    "scalar bg = r(chi2)",
    "clear",
    "set obs 1",
    "gen double v1 = v1",
    "gen double v2 = v2",
    "gen double v3 = v3",
    "gen double dw = dw",
    "gen double bg = bg",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))

  r2_1 <- summary(lm(x1 ~ x2 + x3))$r.squared
  r2_2 <- summary(lm(x2 ~ x1 + x3))$r.squared
  r2_3 <- summary(lm(x3 ~ x1 + x2))$r.squared
  expected_vifs <- sort(1 / (1 - c(r2_1, r2_2, r2_3)), decreasing = TRUE)
  expect_equal(as.numeric(o1$v1[1]), expected_vifs[1], tolerance = 1e-8)
  expect_equal(as.numeric(o1$v2[1]), expected_vifs[2], tolerance = 1e-8)
  expect_equal(as.numeric(o1$v3[1]), expected_vifs[3], tolerance = 1e-8)
  expect_true(as.numeric(o1$dw[1]) > 0 && as.numeric(o1$dw[1]) < 4)
  expect_true(as.numeric(o1$bg[1]) >= 0)

  # Official Stata 19 [TS] prais Example 2 (qsales.dta): estat dwatson & estat bgodfrey
  qsales_path <- file.path(repo_root(), "references", "ucla", "qsales.dta")
  if (file.exists(qsales_path)) {
    s2 <- file.path(td, "qsales.do")
    writeLines(c(
      sprintf('use "%s", clear', qsales_path),
      "tsset t",
      "regress csales isales",
      "estat dwatson",
      "scalar dw = r(dw)",
      "estat bgodfrey, lags(1)",
      "scalar bg_chi2 = r(chi2)",
      "scalar bg_df = r(df)",
      "scalar bg_p = r(p)",
      "clear",
      "set obs 1",
      "gen double dw = dw",
      "gen double bg_chi2 = bg_chi2",
      "gen double bg_df = bg_df",
      "gen double bg_p = bg_p",
      "save out_q.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oq <- haven::read_dta(file.path(td, "out_q.dta"))

    # Stata 19 [TS] prais Example 2 (p. 6-7):
    expect_equal(as.numeric(oq$dw[1]), 0.7347276, tolerance = 1e-6)
    expect_equal(as.numeric(oq$bg_chi2[1]), 7.998, tolerance = 1e-2)
    expect_equal(as.numeric(oq$bg_df[1]), 1)
    expect_equal(as.numeric(oq$bg_p[1]), 0.0047, tolerance = 1e-3)
  }
})

test_that("spearman, ktau, and sdtest match R and official Stata 19 tables (auto.dta)", {
  td <- tempfile("dodo_ranksd_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained checks against R cor(..., method="spearman"/"kendall") & var.test
  df <- data.frame(
    x = c(10, 12, 12, 15, 18, 22, 25, 25, 30, 35),
    y = c(5, 8, 7, 12, 11, 18, 17, 22, 25, 31),
    g = c(rep(0, 5), rep(1, 5))
  )
  haven::write_dta(df, file.path(td, "in.dta"))
  s1 <- file.path(td, "tests.do")
  writeLines(c(
    "use in.dta, clear",
    "spearman x y",
    "scalar sp_n = r(N)",
    "scalar sp_rho = r(rho)",
    "ktau x y",
    "scalar kt_taub = r(tau_b)",
    "sdtest x, by(g)",
    "scalar sd_F = r(F)",
    "scalar sd_p = r(p)",
    "clear",
    "set obs 1",
    "gen double sp_n = sp_n",
    "gen double sp_rho = sp_rho",
    "gen double kt_taub = kt_taub",
    "gen double sd_F = sd_F",
    "gen double sd_p = sd_p",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))

  expect_equal(as.numeric(o1$sp_n[1]), 10)
  expect_equal(as.numeric(o1$sp_rho[1]), cor(df$x, df$y, method = "spearman"), tolerance = 1e-8)
  expect_equal(as.numeric(o1$kt_taub[1]), cor(df$x, df$y, method = "kendall"), tolerance = 1e-8)
  vt <- var.test(df$x[df$g == 0], df$x[df$g == 1])
  expect_equal(as.numeric(o1$sd_F[1]), unname(vt$statistic), tolerance = 1e-8)
  expect_equal(as.numeric(o1$sd_p[1]), vt$p.value, tolerance = 1e-6)

  # Official Stata 19 [R] spearman Example 2 & [R] sdtest Example 1 (auto.dta)
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  if (file.exists(auto_path)) {
    s2 <- file.path(td, "auto_tests.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "spearman mpg rep78",
      "scalar sp_n = r(N)",
      "scalar sp_rho = r(rho)",
      "sdtest mpg == 5",
      "scalar sd_n = r(N)",
      "scalar sd_val = r(sd)",
      "scalar sd_chi2 = r(chi2)",
      "scalar sd_df = r(df)",
      "scalar sd_pl = r(p_l)",
      "scalar sd_pu = r(p_u)",
      "scalar sd_p = r(p)",
      "clear",
      "set obs 1",
      "gen double sp_n = sp_n",
      "gen double sp_rho = sp_rho",
      "gen double sd_n = sd_n",
      "gen double sd_val = sd_val",
      "gen double sd_chi2 = sd_chi2",
      "gen double sd_df = sd_df",
      "gen double sd_pl = sd_pl",
      "gen double sd_pu = sd_pu",
      "gen double sd_p = sd_p",
      "save out_auto.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oa <- haven::read_dta(file.path(td, "out_auto.dta"))

    expect_equal(as.numeric(oa$sp_n[1]), 69)
    expect_equal(as.numeric(oa$sp_rho[1]), 0.3098, tolerance = 1e-4)

    expect_equal(as.numeric(oa$sd_n[1]), 74)
    expect_equal(as.numeric(oa$sd_val[1]), 5.785503, tolerance = 1e-5)
    expect_equal(as.numeric(oa$sd_chi2[1]), 97.7384, tolerance = 1e-3)
    expect_equal(as.numeric(oa$sd_df[1]), 73)
    expect_equal(as.numeric(oa$sd_pl[1]), 0.9717, tolerance = 1e-3)
    expect_equal(as.numeric(oa$sd_pu[1]), 0.0283, tolerance = 1e-3)
    expect_equal(as.numeric(oa$sd_p[1]), 0.0565, tolerance = 1e-3)
  }
})
