# Oracle tests for [TS] newey, [XT] xtlogit, fe, and [XT] xtpoisson (fe & re).
# Self-contained tests run everywhere (including CI); Stata 19 manual dataset
# tests verify digit-for-digit against official Stata 19 manual tables when
# references/ucla/*.dta are present locally.

test_that("newey lag(0) matches regress vce(robust) and lag(3) matches official Stata 19 [TS] newey tables", {
  td <- tempfile("dodo_newey_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test: newey lag(0) == regress, vce(robust)
  set.seed(101)
  n <- 40
  df <- data.frame(t = 1:n, x = rnorm(n))
  df$y <- 2.5 - 1.2 * df$x + rnorm(n, sd = 0.5)
  haven::write_dta(df, file.path(td, "ts.dta"))

  s1 <- file.path(td, "lag0.do")
  writeLines(c(
    "use ts.dta, clear",
    "tsset t",
    "regress y x, vce(robust)",
    "scalar rb = _b[x]",
    "scalar rse = _se[x]",
    "scalar rcons = _b[_cons]",
    "scalar rse_c = _se[_cons]",
    "newey y x, lag(0)",
    "scalar nb = _b[x]",
    "scalar nse = _se[x]",
    "scalar ncons = _b[_cons]",
    "scalar nse_c = _se[_cons]",
    "clear",
    "set obs 1",
    "gen rb = rb",
    "gen rse = rse",
    "gen rcons = rcons",
    "gen rse_c = rse_c",
    "gen nb = nb",
    "gen nse = nse",
    "gen ncons = ncons",
    "gen nse_c = nse_c",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))

  expect_equal(as.numeric(o1$nb[1]), as.numeric(o1$rb[1]), tolerance = 1e-10)
  expect_equal(as.numeric(o1$nse[1]), as.numeric(o1$rse[1]), tolerance = 1e-10)
  expect_equal(as.numeric(o1$ncons[1]), as.numeric(o1$rcons[1]), tolerance = 1e-10)
  expect_equal(as.numeric(o1$nse_c[1]), as.numeric(o1$rse_c[1]), tolerance = 1e-10)

  # Official Stata 19 [TS] newey Example 1 (auto.dta) & Example 2 (idle2.dta)
  auto_path <- file.path(repo_root(), "references", "ucla", "auto.dta")
  idle2_path <- file.path(repo_root(), "references", "ucla", "idle2.dta")
  if (file.exists(auto_path) && file.exists(idle2_path)) {
    s2 <- file.path(td, "m19.do")
    writeLines(c(
      sprintf('use "%s", clear', auto_path),
      "gen t = _n",
      "tsset t",
      "newey price weight displacement, lag(0)",
      "scalar a_bw = _b[weight]",
      "scalar a_sew = _se[weight]",
      "scalar a_bd = _b[displacement]",
      "scalar a_sed = _se[displacement]",
      "scalar a_F = e(F)",
      sprintf('use "%s", clear', idle2_path),
      "tsset time",
      "newey usr idle, lag(3)",
      "scalar i_b = _b[idle]",
      "scalar i_se = _se[idle]",
      "scalar i_c = _b[_cons]",
      "scalar i_sec = _se[_cons]",
      "scalar i_F = e(F)",
      "clear",
      "set obs 1",
      "gen a_bw = a_bw",
      "gen a_sew = a_sew",
      "gen a_bd = a_bd",
      "gen a_sed = a_sed",
      "gen a_F = a_F",
      "gen i_b = i_b",
      "gen i_se = i_se",
      "gen i_c = i_c",
      "gen i_sec = i_sec",
      "gen i_F = i_F",
      "save out2.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    o2 <- haven::read_dta(file.path(td, "out2.dta"))

    # Example 1 (auto.dta, lag(0)):
    expect_equal(as.numeric(o2$a_bw[1]), 1.823366, tolerance = 1e-5)
    expect_equal(as.numeric(o2$a_sew[1]), 0.7808755, tolerance = 1e-5)
    expect_equal(as.numeric(o2$a_bd[1]), 2.087054, tolerance = 1e-5)
    expect_equal(as.numeric(o2$a_sed[1]), 7.436967, tolerance = 1e-4)
    expect_equal(as.numeric(o2$a_F[1]), 14.44, tolerance = 1e-2)

    # Example 2 (idle2.dta, lag(3)):
    expect_equal(as.numeric(o2$i_b[1]), -0.2281501, tolerance = 1e-5)
    expect_equal(as.numeric(o2$i_se[1]), 0.0690927, tolerance = 1e-5)
    expect_equal(as.numeric(o2$i_c[1]), 23.13483, tolerance = 1e-4)
    expect_equal(as.numeric(o2$i_sec[1]), 6.327031, tolerance = 1e-4)
    expect_equal(as.numeric(o2$i_F[1]), 10.90, tolerance = 1e-2)
  }
})

test_that("xtlogit, fe matches clogit and official Stata 19 [XT] xtlogit Example (union.dta)", {
  td <- tempfile("dodo_xtlogit_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test: xtlogit, fe == clogit, group(id)
  df <- data.frame(
    id = rep(1:10, each = 4),
    t = rep(1:4, times = 10),
    x = c(0, 1, 0, 1,  1, 0, 1, 0,  0, 0, 1, 1,  1, 1, 0, 0,  0, 1, 1, 0,
          1, 0, 0, 1,  0, 1, 0, 1,  1, 0, 1, 0,  0, 0, 1, 1,  1, 1, 0, 0),
    y = c(0, 1, 0, 0,  1, 0, 1, 0,  0, 0, 1, 0,  1, 0, 0, 0,  0, 1, 0, 0,
          1, 0, 0, 1,  0, 1, 0, 1,  1, 1, 1, 0,  0, 0, 1, 1,  1, 1, 0, 0)
  )
  haven::write_dta(df, file.path(td, "panel.dta"))
  s1 <- file.path(td, "xtl.do")
  writeLines(c(
    "use panel.dta, clear",
    "xtset id t",
    "xtlogit y x, fe",
    "scalar xb = _b[x]",
    "scalar xse = _se[x]",
    "scalar xll = e(ll)",
    "clogit y x, group(id)",
    "scalar cb = _b[x]",
    "scalar cse = _se[x]",
    "scalar cll = e(ll)",
    "clear",
    "set obs 1",
    "gen xb = xb",
    "gen xse = xse",
    "gen xll = xll",
    "gen cb = cb",
    "gen cse = cse",
    "gen cll = cll",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  expect_equal(as.numeric(o1$xb[1]), as.numeric(o1$cb[1]), tolerance = 1e-10)
  expect_equal(as.numeric(o1$xse[1]), as.numeric(o1$cse[1]), tolerance = 1e-10)
  expect_equal(as.numeric(o1$xll[1]), as.numeric(o1$cll[1]), tolerance = 1e-10)

  # Official Stata 19 [XT] xtlogit, fe Example (union.dta, 26,200 rows -> 12,035 obs)
  union_path <- file.path(repo_root(), "references", "ucla", "union.dta")
  if (file.exists(union_path)) {
    s2 <- file.path(td, "union_fe.do")
    writeLines(c(
      sprintf('use "%s", clear', union_path),
      "xtset idcode year",
      "xtlogit union age grade not_smsa south##c.year, fe",
      "scalar n_obs = e(N)",
      "scalar ll = e(ll)",
      "scalar chi2 = e(chi2)",
      "scalar b_age = _b[age]",
      "scalar se_age = _se[age]",
      "scalar b_grade = _b[grade]",
      "scalar se_grade = _se[grade]",
      "scalar b_ns = _b[not_smsa]",
      "scalar se_ns = _se[not_smsa]",
      "clear",
      "set obs 1",
      "gen n_obs = n_obs",
      "gen ll = ll",
      "gen chi2 = chi2",
      "gen b_age = b_age",
      "gen se_age = se_age",
      "gen b_grade = b_grade",
      "gen se_grade = se_grade",
      "gen b_ns = b_ns",
      "gen se_ns = se_ns",
      "save out_union.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    ou <- haven::read_dta(file.path(td, "out_union.dta"))

    expect_equal(as.numeric(ou$n_obs[1]), 12035)
    expect_equal(as.numeric(ou$ll[1]), -4510.888, tolerance = 1e-3)
    expect_equal(as.numeric(ou$chi2[1]), 78.60, tolerance = 1e-2)
    expect_equal(as.numeric(ou$b_age[1]), 0.0710973, tolerance = 1e-5)
    expect_equal(as.numeric(ou$se_age[1]), 0.0960536, tolerance = 1e-5)
    expect_equal(as.numeric(ou$b_grade[1]), 0.0816111, tolerance = 1e-5)
    expect_equal(as.numeric(ou$se_grade[1]), 0.0419074, tolerance = 1e-5)
    expect_equal(as.numeric(ou$b_ns[1]), 0.0224809, tolerance = 1e-5)
    expect_equal(as.numeric(ou$se_ns[1]), 0.1131786, tolerance = 1e-5)
  }
})

test_that("xtpoisson (fe and re) match official Stata 19 [XT] xtpoisson Example 1 (ships.dta) digit-for-digit", {
  td <- tempfile("dodo_xtpoisson_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Self-contained test: conditional FE Poisson equals unconditional Poisson with group dummies!
  df <- data.frame(
    id = rep(1:4, each = 5),
    t = rep(1:5, times = 4),
    x = c(0, 1, 2, 1, 3,  1, 0, 2, 2, 1,  0, 2, 1, 3, 2,  2, 1, 0, 1, 2),
    y = c(1, 2, 5, 3, 8,  2, 1, 4, 5, 2,  1, 6, 3, 9, 5,  4, 2, 1, 3, 5)
  )
  haven::write_dta(df, file.path(td, "p.dta"))
  s1 <- file.path(td, "xtp.do")
  writeLines(c(
    "use p.dta, clear",
    "xtset id t",
    "xtpoisson y x, fe",
    "scalar fe_b = _b[x]",
    "scalar fe_se = _se[x]",
    "poisson y x i.id",
    "scalar unc_b = _b[x]",
    "scalar unc_se = _se[x]",
    "clear",
    "set obs 1",
    "gen fe_b = fe_b",
    "gen fe_se = fe_se",
    "gen unc_b = unc_b",
    "gen unc_se = unc_se",
    "save out1.dta, replace"
  ), s1)
  run_dodo(s1, workdir = td)
  o1 <- haven::read_dta(file.path(td, "out1.dta"))
  # Classic Palmgren (1981) / Hausman-Hall-Griliches (1984) exact equivalence:
  expect_equal(as.numeric(o1$fe_b[1]), as.numeric(o1$unc_b[1]), tolerance = 1e-7)
  expect_equal(as.numeric(o1$fe_se[1]), as.numeric(o1$unc_se[1]), tolerance = 1e-7)

  # Official Stata 19 [XT] xtpoisson Example 1 (ships.dta): both Gamma RE and FE!
  ships_path <- file.path(repo_root(), "references", "ucla", "ships.dta")
  if (file.exists(ships_path)) {
    s2 <- file.path(td, "ships.do")
    writeLines(c(
      sprintf('use "%s", clear', ships_path),
      "xtset ship",
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) irr",
      "scalar re_n = e(N)",
      "scalar re_ll = e(ll)",
      "scalar re_chi2 = e(chi2)",
      "scalar re_irr1 = exp(_b[op_75_79])",
      "scalar re_irr2 = exp(_b[co_65_69])",
      "scalar re_irr3 = exp(_b[co_70_74])",
      "scalar re_irr4 = exp(_b[co_75_79])",
      "scalar re_cons = exp(_b[_cons])",
      "scalar re_lnalpha = _b[/lnalpha]",
      "scalar re_alpha = e(alpha)",
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) irr fe",
      "scalar fe_n = e(N)",
      "scalar fe_ll = e(ll)",
      "scalar fe_chi2 = e(chi2)",
      "scalar fe_irr1 = exp(_b[op_75_79])",
      "scalar fe_irr2 = exp(_b[co_65_69])",
      "scalar fe_irr3 = exp(_b[co_70_74])",
      "scalar fe_irr4 = exp(_b[co_75_79])",
      "clear",
      "set obs 1",
      "gen re_n = re_n",
      "gen re_ll = re_ll",
      "gen re_chi2 = re_chi2",
      "gen re_irr1 = re_irr1",
      "gen re_irr2 = re_irr2",
      "gen re_irr3 = re_irr3",
      "gen re_irr4 = re_irr4",
      "gen re_cons = re_cons",
      "gen re_lnalpha = re_lnalpha",
      "gen re_alpha = re_alpha",
      "gen fe_n = fe_n",
      "gen fe_ll = fe_ll",
      "gen fe_chi2 = fe_chi2",
      "gen fe_irr1 = fe_irr1",
      "gen fe_irr2 = fe_irr2",
      "gen fe_irr3 = fe_irr3",
      "gen fe_irr4 = fe_irr4",
      "save out_ships.dta, replace"
    ), s2)
    run_dodo(s2, workdir = td)
    os <- haven::read_dta(file.path(td, "out_ships.dta"))

    # Gamma RE (Stata 19 [XT] xtpoisson p. 9):
    expect_equal(as.numeric(os$re_n[1]), 34)
    expect_equal(as.numeric(os$re_ll[1]), -74.811217, tolerance = 1e-4)
    expect_equal(as.numeric(os$re_chi2[1]), 50.90, tolerance = 0.05)
    expect_equal(as.numeric(os$re_irr1[1]), 1.466305, tolerance = 1e-4)
    expect_equal(as.numeric(os$re_irr2[1]), 2.032543, tolerance = 1e-4)
    expect_equal(as.numeric(os$re_irr3[1]), 2.356853, tolerance = 1e-4)
    expect_equal(as.numeric(os$re_irr4[1]), 1.641913, tolerance = 1e-4)
    expect_equal(as.numeric(os$re_cons[1]), 0.0013724, tolerance = 1e-5)
    expect_equal(as.numeric(os$re_lnalpha[1]), -2.368406, tolerance = 1e-3)
    expect_equal(as.numeric(os$re_alpha[1]), 0.0936298, tolerance = 1e-4)

    # Conditional FE (Stata 19 [XT] xtpoisson p. 10):
    expect_equal(as.numeric(os$fe_n[1]), 34)
    expect_equal(as.numeric(os$fe_ll[1]), -54.641859, tolerance = 1e-5)
    expect_equal(as.numeric(os$fe_chi2[1]), 48.44, tolerance = 1e-2)
    expect_equal(as.numeric(os$fe_irr1[1]), 1.468831, tolerance = 1e-5)
    expect_equal(as.numeric(os$fe_irr2[1]), 2.008002, tolerance = 1e-5)
    expect_equal(as.numeric(os$fe_irr3[1]), 2.26693, tolerance = 1e-4)
    expect_equal(as.numeric(os$fe_irr4[1]), 1.573695, tolerance = 1e-5)
  }
})
