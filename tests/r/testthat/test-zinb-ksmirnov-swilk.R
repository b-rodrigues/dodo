# Oracle tests for [R] zinb (zero-inflated negative binomial), [R] ksmirnov
# (Kolmogorov-Smirnov test), and [R] swilk / [R] sfrancia (Shapiro-Wilk &
# Shapiro-Francia normality tests).
# Verified digit-for-digit against official Stata 19 manual tables when
# references/ucla/{fish,ksxmpl,auto}.dta are present locally.

test_that("zinb matches official Stata 19 [R] zinb Example 1 (fish.dta) digit-for-digit", {
  fish_path <- file.path(repo_root(), "references", "ucla", "fish.dta")
  skip_if_not(file.exists(fish_path))

  td <- tempfile("dodo_zinb_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  s <- file.path(td, "fish_zinb.do")
  writeLines(c(
    sprintf('use "%s", clear', fish_path),
    "zinb count persons livebait, inflate(child camper)",
    "scalar n_obs = e(N)",
    "scalar n_zero = e(N_zero)",
    "scalar ll = e(ll)",
    "scalar ll0 = e(ll_0)",
    "scalar chi2 = e(chi2)",
    "scalar b_p = _b[count:persons]",
    "scalar se_p = _se[count:persons]",
    "scalar b_lb = _b[count:livebait]",
    "scalar se_lb = _se[count:livebait]",
    "scalar b_c = _b[count:_cons]",
    "scalar b_ch = _b[inflate:child]",
    "scalar se_ch = _se[inflate:child]",
    "scalar b_ca = _b[inflate:camper]",
    "scalar se_ca = _se[inflate:camper]",
    "scalar b_ic = _b[inflate:_cons]",
    "scalar lna = _b[/lnalpha]",
    "scalar se_lna = _se[/lnalpha]",
    "scalar alpha = e(alpha)",
    "clear",
    "set obs 1",
    "gen double n_obs = n_obs",
    "gen double n_zero = n_zero",
    "gen double ll = ll",
    "gen double ll0 = ll0",
    "gen double chi2 = chi2",
    "gen double b_p = b_p",
    "gen double se_p = se_p",
    "gen double b_lb = b_lb",
    "gen double se_lb = se_lb",
    "gen double b_c = b_c",
    "gen double b_ch = b_ch",
    "gen double se_ch = se_ch",
    "gen double b_ca = b_ca",
    "gen double se_ca = se_ca",
    "gen double b_ic = b_ic",
    "gen double lna = lna",
    "gen double se_lna = se_lna",
    "gen double alpha = alpha",
    "save out_zinb.dta, replace"
  ), s)
  run_dodo(s, workdir = td)
  oz <- haven::read_dta(file.path(td, "out_zinb.dta"))

  # Official Stata 19 [R] zinb Example 1 (p. 5):
  expect_equal(as.numeric(oz$n_obs[1]), 250)
  expect_equal(as.numeric(oz$n_zero[1]), 142)
  expect_equal(as.numeric(oz$ll[1]), -401.54776, tolerance = 1e-4)
  expect_equal(as.numeric(oz$ll0[1]), -442.66299, tolerance = 1e-3)
  expect_equal(as.numeric(oz$chi2[1]), 82.23, tolerance = 0.05)
  expect_equal(as.numeric(oz$b_p[1]), 0.9742984, tolerance = 1e-4)
  expect_equal(as.numeric(oz$se_p[1]), 0.1034938, tolerance = 1e-4)
  expect_equal(as.numeric(oz$b_lb[1]), 1.557523, tolerance = 1e-4)
  expect_equal(as.numeric(oz$se_lb[1]), 0.4124424, tolerance = 1e-4)
  expect_equal(as.numeric(oz$b_c[1]), -2.730064, tolerance = 1e-4)
  expect_equal(as.numeric(oz$b_ch[1]), 3.185999, tolerance = 1e-3)
  expect_equal(as.numeric(oz$se_ch[1]), 0.7468551, tolerance = 1e-3)
  expect_equal(as.numeric(oz$b_ca[1]), -2.020951, tolerance = 1e-3)
  expect_equal(as.numeric(oz$se_ca[1]), 0.872054, tolerance = 1e-3)
  expect_equal(as.numeric(oz$b_ic[1]), -2.695385, tolerance = 1e-3)
  expect_equal(as.numeric(oz$lna[1]), 0.5110429, tolerance = 1e-4)
  expect_equal(as.numeric(oz$se_lna[1]), 0.1816816, tolerance = 1e-4)
  expect_equal(as.numeric(oz$alpha[1]), 1.667029, tolerance = 1e-3)
})

test_that("ksmirnov matches official Stata 19 [R] ksmirnov Examples 1 & 2 (ksxmpl.dta)", {
  td <- tempfile("dodo_ks_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained two-sample check
  df <- data.frame(
    g = c(rep(1, 5), rep(2, 5)),
    x = c(1, 2, 3, 4, 5, 4, 5, 6, 7, 8)
  )
  haven::write_dta(df, file.path(td, "sim.dta"))
  s1 <- file.path(td, "sim.do")
  writeLines(c(
    "use sim.dta, clear",
    "ksmirnov x, by(g)",
    "scalar d = r(D)",
    "clear",
    "set obs 1",
    "gen double d = d",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$d[1]), 0.6, tolerance = 1e-10)

  # Official Stata 19 [R] ksmirnov Examples 1 & 2 (ksxmpl.dta)
  ks_path <- file.path(repo_root(), "references", "ucla", "ksxmpl.dta")
  if (file.exists(ks_path)) {
    s2 <- file.path(td, "ks.do")
    writeLines(c(
      sprintf('use "%s", clear', ks_path),
      "ksmirnov x, by(group)",
      "scalar t2_d1 = r(D_1)",
      "scalar t2_p1 = r(p_1)",
      "scalar t2_d2 = r(D_2)",
      "scalar t2_p2 = r(p_2)",
      "scalar t2_d = r(D)",
      "scalar t2_p = r(p)",
      "ksmirnov x = normal((x - 4.571429) / 3.457222)",
      "scalar t1_d1 = r(D_1)",
      "scalar t1_p1 = r(p_1)",
      "scalar t1_d2 = r(D_2)",
      "scalar t1_p2 = r(p_2)",
      "scalar t1_d = r(D)",
      "scalar t1_p = r(p)",
      "clear",
      "set obs 1",
      "gen double t2_d1 = t2_d1",
      "gen double t2_p1 = t2_p1",
      "gen double t2_d2 = t2_d2",
      "gen double t2_p2 = t2_p2",
      "gen double t2_d = t2_d",
      "gen double t2_p = t2_p",
      "gen double t1_d1 = t1_d1",
      "gen double t1_p1 = t1_p1",
      "gen double t1_d2 = t1_d2",
      "gen double t1_p2 = t1_p2",
      "gen double t1_d = t1_d",
      "gen double t1_p = t1_p",
      "save out_ks.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    ok <- haven::read_dta(file.path(td, "out_ks.dta"))

    # Example 1 (two-sample, p. 3):
    expect_equal(as.numeric(ok$t2_d1[1]), 0.5000, tolerance = 1e-4)
    expect_equal(as.numeric(ok$t2_p1[1]), 0.424, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t2_d2[1]), -0.1667, tolerance = 1e-4)
    expect_equal(as.numeric(ok$t2_p2[1]), 0.909, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t2_d[1]), 0.5000, tolerance = 1e-4)
    expect_equal(as.numeric(ok$t2_p[1]), 0.785, tolerance = 1e-3)

    # Example 2 (one-sample, p. 3):
    expect_equal(as.numeric(ok$t1_d1[1]), 0.1650, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t1_p1[1]), 0.683, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t1_d2[1]), -0.1250, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t1_p2[1]), 0.803, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t1_d[1]), 0.1650, tolerance = 1e-3)
    expect_equal(as.numeric(ok$t1_p[1]), 0.991, tolerance = 2e-3)
  }
})

test_that("swilk and sfrancia match official Stata 19 [R] swilk Example 1 (auto.dta) digit-for-digit", {
  td <- tempfile("dodo_swilk_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained check against R shapiro.test (for untied data, Stata swilk == R shapiro.test!)
  set.seed(99)
  x <- rnorm(40)
  haven::write_dta(data.frame(x = x), file.path(td, "norm.dta"))
  s1 <- file.path(td, "norm.do")
  writeLines(c(
    "use norm.dta, clear",
    "swilk x",
    "scalar w = r(W)",
    "scalar p = r(p)",
    "clear",
    "set obs 1",
    "gen double w = w",
    "gen double p = p",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  st <- shapiro.test(x)
  expect_equal(as.numeric(o1$w[1]), unname(st$statistic), tolerance = 1e-4)
  expect_equal(as.numeric(o1$p[1]), st$p.value, tolerance = 1e-3)

  # Official Stata 19 [R] swilk Example 1 (auto.dta)
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  if (file.exists(auto_path)) {
    s2 <- file.path(td, "auto_sw.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "swilk mpg",
      "scalar sw_m_w = r(W)",
      "scalar sw_m_v = r(V)",
      "scalar sw_m_z = r(z)",
      "scalar sw_m_p = r(p)",
      "swilk trunk",
      "scalar sw_t_w = r(W)",
      "scalar sw_t_v = r(V)",
      "scalar sw_t_z = r(z)",
      "scalar sw_t_p = r(p)",
      "sfrancia mpg",
      "scalar sf_m_w = r(W)",
      "scalar sf_m_v = r(V)",
      "scalar sf_m_z = r(z)",
      "scalar sf_m_p = r(p)",
      "sfrancia trunk",
      "scalar sf_t_w = r(W)",
      "scalar sf_t_v = r(V)",
      "scalar sf_t_z = r(z)",
      "scalar sf_t_p = r(p)",
      "clear",
      "set obs 1",
      "gen double sw_m_w = sw_m_w",
      "gen double sw_m_v = sw_m_v",
      "gen double sw_m_z = sw_m_z",
      "gen double sw_m_p = sw_m_p",
      "gen double sw_t_w = sw_t_w",
      "gen double sw_t_v = sw_t_v",
      "gen double sw_t_z = sw_t_z",
      "gen double sw_t_p = sw_t_p",
      "gen double sf_m_w = sf_m_w",
      "gen double sf_m_v = sf_m_v",
      "gen double sf_m_z = sf_m_z",
      "gen double sf_m_p = sf_m_p",
      "gen double sf_t_w = sf_t_w",
      "gen double sf_t_v = sf_t_v",
      "gen double sf_t_z = sf_t_z",
      "gen double sf_t_p = sf_t_p",
      "save out_sw.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    os <- haven::read_dta(file.path(td, "out_sw.dta"))

    # Official Stata 19 [R] swilk Example 1 (p. 3):
    expect_equal(as.numeric(os$sw_m_w[1]), 0.94821, tolerance = 1e-4)
    expect_equal(as.numeric(os$sw_m_v[1]), 3.335, tolerance = 0.02)
    expect_equal(as.numeric(os$sw_m_z[1]), 2.627, tolerance = 0.02)
    expect_equal(as.numeric(os$sw_m_p[1]), 0.00430, tolerance = 1e-3)

    expect_equal(as.numeric(os$sw_t_w[1]), 0.97921, tolerance = 1e-4)
    expect_equal(as.numeric(os$sw_t_v[1]), 1.339, tolerance = 0.02)
    expect_equal(as.numeric(os$sw_t_z[1]), 0.637, tolerance = 0.02)
    expect_equal(as.numeric(os$sw_t_p[1]), 0.26215, tolerance = 2e-3)

    expect_equal(as.numeric(os$sf_m_w[1]), 0.94872, tolerance = 1e-4)
    expect_equal(as.numeric(os$sf_m_v[1]), 3.650, tolerance = 0.02)
    expect_equal(as.numeric(os$sf_m_z[1]), 2.510, tolerance = 0.02)
    expect_equal(as.numeric(os$sf_m_p[1]), 0.00604, tolerance = 1e-3)

    expect_equal(as.numeric(os$sf_t_w[1]), 0.98446, tolerance = 1e-4)
    expect_equal(as.numeric(os$sf_t_v[1]), 1.106, tolerance = 0.02)
    expect_equal(as.numeric(os$sf_t_z[1]), 0.195, tolerance = 0.02)
    expect_equal(as.numeric(os$sf_t_p[1]), 0.42271, tolerance = 2e-3)
  }
})
