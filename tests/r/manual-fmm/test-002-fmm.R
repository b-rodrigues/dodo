# Stata 19 Finite Mixture Models Reference Manual — fmm
# https://www.stata.com/manuals/fmmfmm.pdf
#
# Quick start syntax forms, options (lcinvariant, lcprob, lclabel, lcbase,
# constraints, vce, level, noheader, nodvheader, notable, nocnsreport,
# coeflegend, noestimate + from(b), startvalues, emopts, weights, by:, svy:,
# collect:, replay), and stored e() / r() results.

test_that("FMM manual 002 fmm: options, syntax variants, stored results, and errors", {
  set.seed(1902)
  n <- 300L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z1 <- rnorm(n)
  grp <- rep(1:30, each = 10)
  cls <- ifelse(runif(n) < fmm_invlogit(0.2 + 0.8 * z1), 2L, 1L)
  y <- ifelse(cls == 1L, 0.0 + 0.5 * x1 - 0.5 * x2 + rnorm(n, 0, 0.7),
              4.0 + 1.5 * x1 + 0.8 * x2 + rnorm(n, 0, 1.0))
  fw <- sample(1:3, n, replace = TRUE)
  pw <- runif(n, 0.5, 2.0)
  df <- data.frame(y = y, x1 = x1, x2 = x2, z1 = z1, grp = grp, fw = fw, pw = pw,
                   cid = ifelse(y > median(y), 2L, 1L),
                   pr1 = ifelse(y > median(y), 0.2, 0.8),
                   pr2 = ifelse(y > median(y), 0.8, 0.2),
                   byvar = rep(1:2, each = n / 2L))

  res <- run_manual_example(
    c(
      'use "fmm_opts.dta", clear',
      'display "STD_BEGIN"',
      "fmm 2, lcprob(z1) lclabel(MyClass) lcbase(2) nolog: regress y x1 x2",
      'display "STD_END"',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_PREFIX=" e(prefix)',
      'display "E_LCLASS=" e(lclass)',
      'display "E_K=" %16.12g e(k)',
      'display "E_KEQ=" %16.12g e(k_eq)',
      'display "E_KDV=" %16.12g e(k_dv)',
      'display "E_RANK=" %16.12g e(rank)',
      'display "E_CONV=" %16.12g e(converged)',
      'display "E_MODEL1=" e(model1)',
      'display "E_MODEL2=" e(model2)',
      'display "E_VCE=" e(vce)',
      'display "E_LK=" %16.12g el(e(lclass_k_levels),1,1)',
      'display "E_LB=" %16.12g el(e(lclass_bases),1,1)',
      'display "E_EN1=" %16.12g el(e(_N),1,1)',
      'display "E_PCLASS_COLS=" %16.12g colsof(e(b_pclass))',
      'display "E_GRAD_COLS=" %16.12g colsof(e(gradient))',
      'display "E_VMB_ROWS=" %16.12g rowsof(e(V_modelbased))',
      'display "E_LL=" %16.12g e(ll)',
      'display "REPLAY_BEGIN"',
      "fmm, noheader nodvheader notable",
      'display "REPLAY_END"',
      'display "NOEST_BEGIN"',
      "fmm 2, noestimate: regress y x1 x2",
      "matrix b0 = e(b)",
      'display "NOEST_COLS=" %16.12g colsof(b0)',
      'display "NOEST_END"',
      "fmm 2, startvalues(zero) from(b0) nolog: regress y x1 x2",
      'display "FROM_LL=" %16.12g e(ll)',
      "fmm 2, startvalues(classid cid) emopts(iterate(10)) nolog: regress y x1 x2",
      'display "CID_LL=" %16.12g e(ll)',
      "fmm 2, startvalues(classpr pr1 pr2) nolog: regress y x1 x2",
      'display "CPR_LL=" %16.12g e(ll)',
      "fmm 2, startvalues(randompr, draws(2) seed(42)) nolog: regress y x1 x2",
      'display "RPR_LL=" %16.12g e(ll)',
      "fmm 2, startvalues(jitter 0.5 0.5, draws(2) seed(42)) nolog: regress y x1 x2",
      'display "JIT_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(coef) nolog: regress y x1 x2",
      'display "INV_COEF_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(errvar) nolog: regress y x1 x2",
      'display "INV_ERR_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(cons) nolog: regress y x1 x2",
      'display "INV_CONS_LL=" %16.12g e(ll)',
      "gen x1_hi = x1 + 10",
      "fmm 2, lcinvariant(cons) nolog: regress y x1_hi x2",
      'display "INV_CONS_DIFF=" %16.12g abs(_b[y:1.Class] - _b[y:2.Class])',
      "by byvar, sort: fmm 2, nolog: regress y x1 x2",
      'display "BY_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(all) nolog: regress y x1 x2",
      'display "INV_ALL_LL=" %16.12g e(ll)',
      "constraint define 1 [y]1.MyClass#c.x1 = [y]2.MyClass#c.x1",
      "constraint define 2 [y]1.MyClass#c.x2 = [y]2.MyClass#c.x2",
      "fmm 2, lclabel(MyClass) constraints(1 2) nocnsreport nolog: regress y x1 x2",
      'display "CNS_ROWS=" %16.12g rowsof(e(Cns))',
      'display "CNS_LL=" %16.12g e(ll)',
      "fmm 2, vce(opg) level(90) nolog: regress y x1 x2",
      'display "OPG_VCE=" e(vce)',
      "fmm 2, vce(robust) nolog: regress y x1 x2",
      'display "ROB_VCE=" e(vce)',
      "fmm 2, vce(cluster grp) nolog: regress y x1 x2",
      'display "CL_N=" %16.12g e(N_clust)',
      "fmm 2 [fweight=fw], nolog: regress y x1 x2",
      'display "FW_N=" %16.12g e(N)',
      'display "FW_WT=" e(wtype)',
      "fmm 2 [pweight=pw], nolog: regress y x1 x2",
      'display "PW_VCE=" e(vce)',
      "fmm 2 [iweight=pw], nolog: regress y x1 x2",
      'display "IW_WT=" e(wtype)',
      "fmm: (regress y x1 x2, lcprob(z1)) (regress y x1)",
      'display "HYB_LL=" %16.12g e(ll)',
      "svyset grp [pweight=pw]",
      "svy: fmm 2, nolog: regress y x1 x2",
      'display "SVY_PRE=" e(prefix)',
      'display "SVY_VCE=" e(vce)',
      "capture noisily fmm, lcprob(z1): (regress y x1, lcprob(x2)) (regress y x2)",
      'display "ERR_DUP_LCP=" _rc',
      "capture noisily svy: fmm 2, vce(robust): regress y x1",
      'display "ERR_SVY_VCE=" _rc'
    ),
    dta_files = list("fmm_opts.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  std <- manual_section(res, "STD_BEGIN", "STD_END")
  expect_manual_output_match(std, "2\\.MyClass\\s+\\(base outcome\\)")
  expect_manual_output_match(std, "1\\.MyClass")

  expect_identical(manual_tag(res, "E_CMD"), "gsem")
  expect_identical(manual_tag(res, "E_CMD2"), "fmm")
  expect_identical(manual_tag(res, "E_PREFIX"), "fmm")
  expect_identical(manual_tag(res, "E_LCLASS"), "MyClass")
  expect_equal(manual_num(res, "E_KDV"), 1)
  expect_equal(manual_num(res, "E_CONV"), 1)
  expect_identical(manual_tag(res, "E_MODEL1"), "regress")
  expect_identical(manual_tag(res, "E_MODEL2"), "regress")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_equal(manual_num(res, "E_LK"), 2)
  expect_equal(manual_num(res, "E_LB"), 2)
  expect_equal(manual_num(res, "E_EN1"), n)
  expect_equal(manual_num(res, "E_PCLASS_COLS"), manual_num(res, "E_K"))
  expect_equal(manual_num(res, "E_GRAD_COLS"), manual_num(res, "E_K"))
  expect_equal(manual_num(res, "E_VMB_ROWS"), manual_num(res, "E_K"))

  rep <- manual_section(res, "REPLAY_BEGIN", "REPLAY_END")
  expect_false(any(grepl("Number of obs", rep$lines)))

  expect_true(manual_num(res, "NOEST_COLS") > 0)
  expect_true(is.finite(manual_num(res, "FROM_LL")))
  expect_true(is.finite(manual_num(res, "CID_LL")))
  expect_true(is.finite(manual_num(res, "CPR_LL")))
  expect_true(is.finite(manual_num(res, "RPR_LL")))
  expect_true(is.finite(manual_num(res, "JIT_LL")))

  # lcinvariant(all) <= lcinvariant(coef) <= unconstrained
  expect_true(manual_num(res, "INV_ALL_LL") <= manual_num(res, "INV_COEF_LL") + 1e-3)
  expect_true(manual_num(res, "INV_ALL_LL") <= manual_num(res, "INV_ERR_LL") + 1e-3)
  expect_true(manual_num(res, "INV_ALL_LL") <= manual_num(res, "INV_CONS_LL") + 1e-3)
  expect_true(manual_num(res, "INV_CONS_DIFF") < 1e-7)
  expect_true(is.finite(manual_num(res, "BY_LL")))
  expect_true(manual_num(res, "CNS_ROWS") >= 1)
  expect_manual_num_approx(res, "CNS_LL", manual_num(res, "INV_COEF_LL"), tol = 1e-2)

  expect_identical(manual_tag(res, "OPG_VCE"), "opg")
  expect_identical(manual_tag(res, "ROB_VCE"), "robust")
  expect_equal(manual_num(res, "CL_N"), 30)
  expect_equal(manual_num(res, "FW_N"), sum(fw))
  expect_identical(manual_tag(res, "FW_WT"), "fweight")
  expect_identical(manual_tag(res, "PW_VCE"), "robust")
  expect_identical(manual_tag(res, "IW_WT"), "iweight")
  expect_true(is.finite(manual_num(res, "HYB_LL")))
  expect_identical(manual_tag(res, "SVY_VCE"), "linearized")
  expect_equal(manual_num(res, "ERR_DUP_LCP"), 198)
  expect_equal(manual_num(res, "ERR_SVY_VCE"), 198)
})
