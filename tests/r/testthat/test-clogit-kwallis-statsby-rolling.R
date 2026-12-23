# Oracle tests for [R] clogit, [R] kwallis, [D] statsby, and [TS] rolling.
# Self-contained tests run everywhere (including CI); Stata 19 manual dataset
# tests verify digit-for-digit against official Stata 19 manual tables when
# references/ucla/*.dta are present locally.

test_that("clogit matches closed-form 1:1 matched pairs and fweight Example 3 from Stata 19 manual", {
  # Stata 19 [R] clogit Example 3 (p. 11): 56 matched pairs with frequency weights
  # 8 (1,1), 22 (1,0), 8 (0,1), 18 (0,0) -> OR = 22/8 = 2.75, LL = -35.419282
  td <- tempfile("dodo_clogit_ex3_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  script <- file.path(td, "test.do")
  writeLines(c(
    "clear",
    "input id case exposed weight",
    "1 1 1 8",
    "1 0 1 8",
    "2 1 1 22",
    "2 0 0 22",
    "3 1 0 8",
    "3 0 1 8",
    "4 1 0 18",
    "4 0 0 18",
    "end",
    "clogit case exposed [fw=weight], group(id) or",
    "scalar b_exp = _b[exposed]",
    "scalar se_exp = _se[exposed]",
    "scalar or_exp = exp(_b[exposed])",
    "scalar se_or = exp(_b[exposed]) * _se[exposed]",
    "scalar ll = e(ll)",
    "scalar n_obs = e(N)",
    "scalar chi2 = e(chi2)",
    "scalar r2p = e(r2_p)",
    "clear",
    "set obs 1",
    "gen b_exp = b_exp",
    "gen se_exp = se_exp",
    "gen or_exp = or_exp",
    "gen se_or = se_or",
    "gen ll = ll",
    "gen n_obs = n_obs",
    "gen chi2 = chi2",
    "gen r2p = r2p",
    "save out.dta, replace"
  ), script)

  run_dodo(script, workdir = td)
  out <- haven::read_dta(file.path(td, "out.dta"))

  # Official Stata 19 [R] clogit Example 3 (p. 11) values:
  expect_equal(as.numeric(out$n_obs[1]), 112)
  expect_equal(as.numeric(out$or_exp[1]), 2.75, tolerance = 1e-6)
  expect_equal(as.numeric(out$se_or[1]), 1.135369, tolerance = 1e-5)
  expect_equal(as.numeric(out$ll[1]), -35.419282, tolerance = 1e-5)
  expect_equal(as.numeric(out$chi2[1]), 6.79, tolerance = 1e-2)
  expect_equal(as.numeric(out$r2p[1]), 0.0875, tolerance = 1e-4)
})

test_that("clogit matches official Stata 19 [R] clogit Example 1 (clogitid.dta) and Example 2 (lowbirth2.dta) digit-for-digit", {
  clogitid_path <- file.path(repo_root(), "references", "ucla", "clogitid.dta")
  lowbirth2_path <- file.path(repo_root(), "references", "ucla", "lowbirth2.dta")
  skip_if_not(file.exists(clogitid_path) && file.exists(lowbirth2_path))

  td <- tempfile("dodo_clogit_m19_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Example 1: k1:k2 matching (multiple positive outcomes per group)
  s1 <- file.path(td, "ex1.do")
  writeLines(c(
    sprintf('use "%s", clear', clogitid_path),
    "clogit y x1 x2, group(id)",
    "scalar n1 = e(N)",
    "scalar ll1 = e(ll)",
    "scalar chi2_1 = e(chi2)",
    "scalar r2p_1 = e(r2_p)",
    "scalar bx1 = _b[x1]",
    "scalar sex1 = _se[x1]",
    "scalar bx2 = _b[x2]",
    "scalar sex2 = _se[x2]",
    "clear",
    "set obs 1",
    "gen n1 = n1",
    "gen ll1 = ll1",
    "gen chi2_1 = chi2_1",
    "gen r2p_1 = r2p_1",
    "gen bx1 = bx1",
    "gen sex1 = sex1",
    "gen bx2 = bx2",
    "gen sex2 = sex2",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))

  expect_equal(as.numeric(o1$n1[1]), 369)
  expect_equal(as.numeric(o1$ll1[1]), -123.41386, tolerance = 1e-5)
  expect_equal(as.numeric(o1$chi2_1[1]), 9.07, tolerance = 1e-2)
  expect_equal(as.numeric(o1$r2p_1[1]), 0.0355, tolerance = 1e-4)
  expect_equal(as.numeric(o1$bx1[1]), 0.653363, tolerance = 1e-5)
  expect_equal(as.numeric(o1$sex1[1]), 0.2875215, tolerance = 1e-5)
  expect_equal(as.numeric(o1$bx2[1]), 0.0659169, tolerance = 1e-5)
  expect_equal(as.numeric(o1$sex2[1]), 0.0449555, tolerance = 1e-5)

  # Example 2: lowbirth2.dta with factor variable i.race
  s2 <- file.path(td, "ex2.do")
  writeLines(c(
    sprintf('use "%s", clear', lowbirth2_path),
    "clogit low lwt smoke ptd ht ui i.race, group(pairid) nolog",
    "scalar n2 = e(N)",
    "scalar ll2 = e(ll)",
    "scalar chi2_2 = e(chi2)",
    "scalar r2p_2 = e(r2_p)",
    "scalar b_lwt = _b[lwt]",
    "scalar se_lwt = _se[lwt]",
    "scalar b_smoke = _b[smoke]",
    "scalar se_smoke = _se[smoke]",
    "scalar b_ptd = _b[ptd]",
    "scalar b_ht = _b[ht]",
    "scalar b_ui = _b[ui]",
    "scalar b_r2 = _b[2.race]",
    "scalar b_r3 = _b[3.race]",
    "test 2.race 3.race",
    "scalar t_chi2 = r(chi2)",
    "scalar t_p = r(p)",
    "clear",
    "set obs 1",
    "gen n2 = n2",
    "gen ll2 = ll2",
    "gen chi2_2 = chi2_2",
    "gen r2p_2 = r2p_2",
    "gen b_lwt = b_lwt",
    "gen se_lwt = se_lwt",
    "gen b_smoke = b_smoke",
    "gen se_smoke = se_smoke",
    "gen b_ptd = b_ptd",
    "gen b_ht = b_ht",
    "gen b_ui = b_ui",
    "gen b_r2 = b_r2",
    "gen b_r3 = b_r3",
    "gen t_chi2 = t_chi2",
    "gen t_p = t_p",
    "save out2.dta, replace"
  ), s2)
  run_dodo(s2, workdir = td)
  o2 <- haven::read_dta(file.path(td, "out2.dta"))

  expect_equal(as.numeric(o2$n2[1]), 112)
  expect_equal(as.numeric(o2$ll2[1]), -25.794271, tolerance = 1e-5)
  expect_equal(as.numeric(o2$chi2_2[1]), 26.04, tolerance = 1e-2)
  expect_equal(as.numeric(o2$r2p_2[1]), 0.3355, tolerance = 1e-4)
  expect_equal(as.numeric(o2$b_lwt[1]), -0.0183757, tolerance = 1e-5)
  expect_equal(as.numeric(o2$se_lwt[1]), 0.0100806, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_smoke[1]), 1.400656, tolerance = 1e-5)
  expect_equal(as.numeric(o2$se_smoke[1]), 0.6278396, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_ptd[1]), 1.808009, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_ht[1]), 2.361152, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_ui[1]), 1.401929, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_r2[1]), 0.5713643, tolerance = 1e-5)
  expect_equal(as.numeric(o2$b_r3[1]), -0.0253148, tolerance = 1e-5)
  expect_equal(as.numeric(o2$t_chi2[1]), 0.88, tolerance = 1e-2)
  expect_equal(as.numeric(o2$t_p[1]), 0.6436, tolerance = 1e-3)
})

test_that("kwallis matches R kruskal.test and official Stata 19 [R] kwallis Example 1 (census.dta)", {
  td <- tempfile("dodo_kwallis_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test with ties against R kruskal.test (which computes tie-adjusted H)
  df <- data.frame(
    g = c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3),
    y = c(10, 12, 12, 15, 18, 20, 20, 22, 25, 25, 30, 35)
  )
  haven::write_dta(df, file.path(td, "in.dta"))
  script <- file.path(td, "kw.do")
  writeLines(c(
    "use in.dta, clear",
    "kwallis y, by(g)",
    "scalar df = r(df)",
    "scalar chi2 = r(chi2)",
    "scalar chi2_adj = r(chi2_adj)",
    "scalar p = r(p)",
    "scalar p_adj = r(p_adj)",
    "clear",
    "set obs 1",
    "gen df = df",
    "gen chi2 = chi2",
    "gen chi2_adj = chi2_adj",
    "gen p = p",
    "gen p_adj = p_adj",
    "save out.dta, replace"
  ), script)
  run_dodo(script, workdir = td)
  out <- haven::read_dta(file.path(td, "out.dta"))
  kt <- kruskal.test(y ~ g, data = df)

  expect_equal(as.numeric(out$df[1]), 2)
  expect_equal(as.numeric(out$chi2_adj[1]), unname(kt$statistic), tolerance = 1e-8)
  expect_equal(as.numeric(out$p_adj[1]), kt$p.value, tolerance = 1e-8)

  # Official Stata 19 [R] kwallis Example 1 (census.dta):
  census_path <- file.path(repo_root(), "references", "ucla", "census.dta")
  if (file.exists(census_path)) {
    s2 <- file.path(td, "census_kw.do")
    writeLines(c(
      sprintf('use "%s", clear', census_path),
      "kwallis medage, by(region)",
      "scalar df = r(df)",
      "scalar chi2 = r(chi2)",
      "scalar chi2_adj = r(chi2_adj)",
      "scalar p = r(p)",
      "scalar p_adj = r(p_adj)",
      "clear",
      "set obs 1",
      "gen df = df",
      "gen chi2 = chi2",
      "gen chi2_adj = chi2_adj",
      "gen p = p",
      "gen p_adj = p_adj",
      "save out_census.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oc <- haven::read_dta(file.path(td, "out_census.dta"))

    expect_equal(as.numeric(oc$df[1]), 3)
    expect_equal(as.numeric(oc$chi2[1]), 17.041, tolerance = 1e-3)
    expect_equal(as.numeric(oc$chi2_adj[1]), 17.062, tolerance = 1e-3)
    expect_equal(as.numeric(oc$p[1]), 0.0007, tolerance = 1e-4)
    expect_equal(as.numeric(oc$p_adj[1]), 0.0007, tolerance = 1e-4)
  }
})

test_that("statsby matches grouped OLS and official Stata 19 [D] statsby Example 1 (auto.dta)", {
  td <- tempfile("dodo_statsby_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test
  set.seed(123)
  df <- data.frame(
    grp = rep(c(1, 2), each = 10),
    x = rnorm(20),
    y = 0
  )
  df$y <- ifelse(df$grp == 1, 2 + 3 * df$x, -1 + 5 * df$x) + rnorm(20, sd = 0.2)
  haven::write_dta(df, file.path(td, "in.dta"))

  s1 <- file.path(td, "sb.do")
  writeLines(c(
    "use in.dta, clear",
    "statsby _b _se, by(grp) clear nodots: regress y x",
    "save out.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  out <- haven::read_dta(file.path(td, "out.dta"))
  m1 <- summary(lm(y ~ x, data = df[df$grp == 1, ]))
  m2 <- summary(lm(y ~ x, data = df[df$grp == 2, ]))

  expect_equal(nrow(out), 2)
  expect_equal(as.numeric(out$`_b_x`[1]), unname(coef(m1)["x", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(out$`_b_cons`[1]), unname(coef(m1)["(Intercept)", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(out$`_se_x`[1]), unname(coef(m1)["x", "Std. Error"]), tolerance = 1e-8)
  expect_equal(as.numeric(out$`_b_x`[2]), unname(coef(m2)["x", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(out$`_se_cons`[2]), unname(coef(m2)["(Intercept)", "Std. Error"]), tolerance = 1e-8)

  # Official Stata 19 [D] statsby Example 1 (auto.dta):
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  if (file.exists(auto_path)) {
    s2 <- file.path(td, "auto_sb.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "statsby _b _se, by(foreign) clear nodots: regress price weight length mpg",
      "save out_auto.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oa <- haven::read_dta(file.path(td, "out_auto.dta"))

    expect_equal(nrow(oa), 2)
    expect_equal(as.numeric(oa$`_b_weight`[1]), 6.767233, tolerance = 1e-5)
    expect_equal(as.numeric(oa$`_b_length`[1]), -109.9518, tolerance = 1e-3)
    expect_equal(as.numeric(oa$`_b_mpg`[1]), 142.7663, tolerance = 1e-3)
    expect_equal(as.numeric(oa$`_b_cons`[1]), 2359.475, tolerance = 1e-2)
    expect_equal(as.numeric(oa$`_b_weight`[2]), 4.784841, tolerance = 1e-5)
    expect_equal(as.numeric(oa$`_b_length`[2]), 13.39052, tolerance = 1e-4)
    expect_equal(as.numeric(oa$`_b_mpg`[2]), -18.4072, tolerance = 1e-4)
    expect_equal(as.numeric(oa$`_b_cons`[2]), -6497.49, tolerance = 1e-2)
    expect_equal(as.numeric(oa$`_se_weight`[1]), 1.226326, tolerance = 1e-5)
    expect_equal(as.numeric(oa$`_se_weight`[2]), 1.670006, tolerance = 1e-5)
  }
})

test_that("rolling matches rolling/recursive OLS and official Stata 19 [TS] rolling Example 1 (ibm.dta)", {
  td <- tempfile("dodo_rolling_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test (rolling + recursive)
  set.seed(42)
  n <- 30
  df <- data.frame(t = 1:n, x = rnorm(n))
  df$y <- 1.5 + 2.0 * df$x + rnorm(n, sd = 0.1)
  haven::write_dta(df, file.path(td, "ts.dta"))

  s1 <- file.path(td, "roll.do")
  writeLines(c(
    "use ts.dta, clear",
    "tsset t",
    "rolling _b _se, window(10) clear nodots: regress y x",
    "save out_roll.dta, replace",
    "use ts.dta, clear",
    "tsset t",
    "rolling _b, window(10) recursive clear nodots: regress y x",
    "save out_rec.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  oroll <- haven::read_dta(file.path(td, "out_roll.dta"))
  orec <- haven::read_dta(file.path(td, "out_rec.dta"))

  expect_equal(nrow(oroll), 21) # 1..10 through 21..30
  expect_equal(as.numeric(oroll$start[1]), 1)
  expect_equal(as.numeric(oroll$end[1]), 10)
  expect_equal(as.numeric(oroll$start[21]), 21)
  expect_equal(as.numeric(oroll$end[21]), 30)
  m_first <- summary(lm(y ~ x, data = df[1:10, ]))
  m_last <- summary(lm(y ~ x, data = df[21:30, ]))
  expect_equal(as.numeric(oroll$`_b_x`[1]), unname(coef(m_first)["x", "Estimate"]), tolerance = 1e-8)
  expect_equal(as.numeric(oroll$`_se_x`[1]), unname(coef(m_first)["x", "Std. Error"]), tolerance = 1e-8)
  expect_equal(as.numeric(oroll$`_b_x`[21]), unname(coef(m_last)["x", "Estimate"]), tolerance = 1e-8)

  # Recursive: start stays 1, end goes 10..30
  expect_equal(nrow(orec), 21)
  expect_equal(as.numeric(orec$start[21]), 1)
  expect_equal(as.numeric(orec$end[21]), 30)
  m_full <- lm(y ~ x, data = df)
  expect_equal(as.numeric(orec$`_b_x`[21]), unname(coef(m_full)["x"]), tolerance = 1e-8)

  # Official Stata 19 [TS] rolling Example 1 (ibm.dta):
  ibm_path <- file.path(repo_root(), "references", "ucla", "ibm.dta")
  if (file.exists(ibm_path)) {
    s2 <- file.path(td, "ibm_roll.do")
    writeLines(c(
      sprintf('use "%s", clear', ibm_path),
      "tsset t",
      "generate ibmadj = ibm - irx",
      "generate spxadj = spx - irx",
      "rolling _b _se, window(200) saving(betas, replace) keep(date) nodots: regress ibmadj spxadj",
      "use betas, clear",
      "save out_ibm.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    oibm <- haven::read_dta(file.path(td, "out_ibm.dta"))

    expect_equal(nrow(oibm), 295)
    expect_equal(as.numeric(oibm$start[1:3]), c(1, 2, 3))
    expect_equal(as.numeric(oibm$end[1:3]), c(200, 201, 202))
    expect_equal(as.numeric(oibm$`_b_spxadj`[1]), 1.043422, tolerance = 1e-5)
    expect_equal(as.numeric(oibm$`_b_cons`[1]), -0.0181504, tolerance = 1e-5)
    expect_equal(as.numeric(oibm$`_se_spxadj`[1]), 0.0658531, tolerance = 1e-5)
    expect_equal(as.numeric(oibm$`_se_cons`[1]), 0.0748295, tolerance = 1e-5)
    expect_equal(as.numeric(oibm$`_b_spxadj`[2]), 1.039024, tolerance = 1e-5)
    expect_equal(as.numeric(oibm$`_b_spxadj`[3]), 1.038371, tolerance = 1e-5)
  }
})
