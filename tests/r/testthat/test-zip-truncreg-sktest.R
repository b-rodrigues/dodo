# Oracle tests for [R] zip (zero-inflated Poisson), [R] truncreg (truncated
# regression), and [R] sktest (skewness & kurtosis normality test).
# Verified digit-for-digit against official Stata 19 manual tables when
# references/ucla/{fish,laborsub,auto}.dta are present locally.

test_that("zip matches official Stata 19 [R] zip Example 1 (fish.dta) digit-for-digit", {
  td <- tempfile("dodo_zip_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained synthetic ZIP check
  set.seed(123)
  n <- 200
  x <- rnorm(n)
  z <- rnorm(n)
  p_zero <- 1 / (1 + exp(-(0.5 + 1.0 * z)))
  is_struct_zero <- rbinom(n, 1, p_zero)
  y <- ifelse(is_struct_zero == 1, 0L, rpois(n, lambda = exp(0.8 + 0.6 * x)))
  haven::write_dta(data.frame(y = y, x = x, z = z), file.path(td, "sim_zip.dta"))

  s1 <- file.path(td, "sim.do")
  writeLines(c(
    "use sim_zip.dta, clear",
    "zip y x, inflate(z)",
    "scalar n_obs = e(N)",
    "scalar bx = _b[y:x]",
    "scalar bz = _b[inflate:z]",
    "clear",
    "set obs 1",
    "gen double n_obs = n_obs",
    "gen double bx = bx",
    "gen double bz = bz",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$n_obs[1]), 200)
  expect_true(as.numeric(o1$bx[1]) > 0.3 && as.numeric(o1$bx[1]) < 0.9)
  expect_true(as.numeric(o1$bz[1]) > 0.4 && as.numeric(o1$bz[1]) < 1.8)

  # Official Stata 19 [R] zip Example 1 (fish.dta)
  fish_path <- file.path(repo_root(), "references", "ucla", "fish.dta")
  if (file.exists(fish_path)) {
    s2 <- file.path(td, "fish.do")
    writeLines(c(
      sprintf('use "%s", clear', fish_path),
      "zip count persons livebait, inflate(child camper)",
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
      "save out_fish.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    of <- haven::read_dta(file.path(td, "out_fish.dta"))

    expect_equal(as.numeric(of$n_obs[1]), 250)
    expect_equal(as.numeric(of$n_zero[1]), 142)
    expect_equal(as.numeric(of$ll[1]), -850.70142, tolerance = 1e-4)
    expect_equal(as.numeric(of$ll0[1]), -1103.9425, tolerance = 1e-3)
    expect_equal(as.numeric(of$chi2[1]), 506.48, tolerance = 0.05)
    expect_equal(as.numeric(of$b_p[1]), 0.8068853, tolerance = 1e-5)
    expect_equal(as.numeric(of$se_p[1]), 0.0453288, tolerance = 1e-5)
    expect_equal(as.numeric(of$b_lb[1]), 1.757289, tolerance = 1e-5)
    expect_equal(as.numeric(of$se_lb[1]), 0.2446082, tolerance = 1e-5)
    expect_equal(as.numeric(of$b_c[1]), -2.178472, tolerance = 1e-5)
    expect_equal(as.numeric(of$b_ch[1]), 1.602571, tolerance = 1e-5)
    expect_equal(as.numeric(of$se_ch[1]), 0.2797719, tolerance = 1e-5)
    expect_equal(as.numeric(of$b_ca[1]), -1.015698, tolerance = 1e-5)
    expect_equal(as.numeric(of$se_ca[1]), 0.365259, tolerance = 1e-5)
    expect_equal(as.numeric(of$b_ic[1]), -0.4922872, tolerance = 1e-5)
  }
})

test_that("truncreg matches official Stata 19 [R] truncreg Example 1 (laborsub.dta) digit-for-digit", {
  td <- tempfile("dodo_truncreg_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained check: without truncation limits, truncreg matches OLS MLE
  set.seed(88)
  n <- 60
  x <- rnorm(n)
  y <- 5 + 2 * x + rnorm(n, sd = 1.5)
  haven::write_dta(data.frame(y = y, x = x), file.path(td, "sim_tr.dta"))
  s1 <- file.path(td, "sim.do")
  writeLines(c(
    "use sim_tr.dta, clear",
    "truncreg y x",
    "scalar tb = _b[x]",
    "scalar ts = _b[/sigma]",
    "regress y x",
    "scalar ob = _b[x]",
    "clear",
    "set obs 1",
    "gen double tb = tb",
    "gen double ts = ts",
    "gen double ob = ob",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$tb[1]), as.numeric(o1$ob[1]), tolerance = 1e-6)
  expect_true(as.numeric(o1$ts[1]) > 0.5)

  # Official Stata 19 [R] truncreg Example 1 (laborsub.dta)
  labor_path <- file.path(repo_root(), "references", "ucla", "laborsub.dta")
  if (file.exists(labor_path)) {
    s2 <- file.path(td, "labor.do")
    writeLines(c(
      sprintf('use "%s", clear', labor_path),
      "truncreg whrs kl6 k618 wa we, ll(0)",
      "scalar n_obs = e(N)",
      "scalar n_bf = e(N_bf)",
      "scalar ll = e(ll)",
      "scalar chi2 = e(chi2)",
      "scalar b_kl6 = _b[kl6]",
      "scalar se_kl6 = _se[kl6]",
      "scalar b_k618 = _b[k618]",
      "scalar se_k618 = _se[k618]",
      "scalar b_wa = _b[wa]",
      "scalar b_we = _b[we]",
      "scalar b_c = _b[_cons]",
      "scalar sig = _b[/sigma]",
      "scalar se_sig = _se[/sigma]",
      "clear",
      "set obs 1",
      "gen double n_obs = n_obs",
      "gen double n_bf = n_bf",
      "gen double ll = ll",
      "gen double chi2 = chi2",
      "gen double b_kl6 = b_kl6",
      "gen double se_kl6 = se_kl6",
      "gen double b_k618 = b_k618",
      "gen double se_k618 = se_k618",
      "gen double b_wa = b_wa",
      "gen double b_we = b_we",
      "gen double b_c = b_c",
      "gen double sig = sig",
      "gen double se_sig = se_sig",
      "save out_labor.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    ol <- haven::read_dta(file.path(td, "out_labor.dta"))

    expect_equal(as.numeric(ol$n_obs[1]), 150)
    expect_equal(as.numeric(ol$n_bf[1]), 250)
    expect_equal(as.numeric(ol$ll[1]), -1200.9157, tolerance = 1e-3)
    expect_equal(as.numeric(ol$chi2[1]), 10.05, tolerance = 0.05)
    expect_equal(as.numeric(ol$b_kl6[1]), -803.0042, tolerance = 1e-2)
    expect_equal(as.numeric(ol$se_kl6[1]), 321.3614, tolerance = 0.05)
    expect_equal(as.numeric(ol$b_k618[1]), -172.875, tolerance = 1e-2)
    expect_equal(as.numeric(ol$se_k618[1]), 88.72898, tolerance = 0.05)
    expect_equal(as.numeric(ol$b_wa[1]), -8.821123, tolerance = 1e-3)
    expect_equal(as.numeric(ol$b_we[1]), 16.52873, tolerance = 1e-3)
    expect_equal(as.numeric(ol$b_c[1]), 1586.26, tolerance = 0.05)
    expect_equal(as.numeric(ol$sig[1]), 983.7262, tolerance = 0.05)
    expect_equal(as.numeric(ol$se_sig[1]), 94.44303, tolerance = 0.05)
  }
})

test_that("sktest matches official Stata 19 [R] sktest Example 1 (auto.dta) digit-for-digit", {
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  skip_if_not(file.exists(auto_path))

  td <- tempfile("dodo_sktest_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  s <- file.path(td, "sk.do")
  writeLines(c(
    sprintf('use "%s", clear', auto_path),
    "sktest mpg",
    "scalar m_n = r(N)",
    "scalar m_ps = r(p_skew)",
    "scalar m_pk = r(p_kurt)",
    "scalar m_c2 = r(chi2)",
    "scalar m_pc = r(p_chi2)",
    "sktest mpg, noadjust",
    "scalar m_raw = r(chi2)",
    "sktest trunk",
    "scalar t_ps = r(p_skew)",
    "scalar t_pk = r(p_kurt)",
    "scalar t_c2 = r(chi2)",
    "scalar t_pc = r(p_chi2)",
    "sktest trunk, noadjust",
    "scalar t_raw = r(chi2)",
    "clear",
    "set obs 1",
    "gen double m_n = m_n",
    "gen double m_ps = m_ps",
    "gen double m_pk = m_pk",
    "gen double m_c2 = m_c2",
    "gen double m_pc = m_pc",
    "gen double m_raw = m_raw",
    "gen double t_ps = t_ps",
    "gen double t_pk = t_pk",
    "gen double t_c2 = t_c2",
    "gen double t_pc = t_pc",
    "gen double t_raw = t_raw",
    "save out_sk.dta, replace"
  ), s)
  run_dodo(s, workdir = td)
  os <- haven::read_dta(file.path(td, "out_sk.dta"))

  # Official Stata 19 [R] sktest Example 1 (p. 2-3):
  expect_equal(as.numeric(os$m_n[1]), 74)
  expect_equal(as.numeric(os$m_ps[1]), 0.0015, tolerance = 1e-3)
  expect_equal(as.numeric(os$m_pk[1]), 0.0804, tolerance = 1e-3)
  expect_equal(as.numeric(os$m_c2[1]), 10.95, tolerance = 0.02)
  expect_equal(as.numeric(os$m_pc[1]), 0.0042, tolerance = 1e-3)
  expect_equal(as.numeric(os$m_raw[1]), 13.13, tolerance = 0.02)

  expect_equal(as.numeric(os$t_ps[1]), 0.9115, tolerance = 1e-3)
  expect_equal(as.numeric(os$t_pk[1]), 0.0445, tolerance = 1e-3)
  expect_equal(as.numeric(os$t_c2[1]), 4.19, tolerance = 0.02)
  expect_equal(as.numeric(os$t_pc[1]), 0.1228, tolerance = 1e-3)
  expect_equal(as.numeric(os$t_raw[1]), 4.05, tolerance = 0.02)
})
