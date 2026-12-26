# Stata 19 Base Reference Manual — rocreg
# https://www.stata.com/manuals/rrocreg.pdf
#
# Covers:
#   - Example 1: nonparametric AUC on hanley.dta + roctab + e() stored results
#   - Example 2: multiple classifiers on ct2.dta (roccomp + rocreg)
#   - Example 3: roc(.7), roc(.2), invroc(.6), pauc(.5) with bootcc on wiedat2b.dta
#   - Example 4: linear covariate adjustment on nnhs.dta (nobootstrap, cluster, _fpr_/_roc_)
#   - Example 5: covariate stratification & pvc(normal) on dp.dta
#   - Example 6: parametric probit estimating equations with linear ctrlcov on nnhs.dta
#   - Example 7: parametric probit with ctrlfprall & nobstrata on dp.dta
#   - Example 8: marginal probit on hanley.dta (rocfit + rocreg)
#   - Example 9: marginal probit multiple classifiers on ct2.dta (roccomp binormal + rocreg)
#   - Example 10: ML ROC single classifier on dp.dta
#   - Example 11: ML ROC multiple classifiers on nnhs.dta
#   - Example 12: ML ROC marginal model on hanley.dta (+ e() checks without nolog)
#   - Example 13: ML ROC marginal multiple classifiers on ct2.dta
#   - Example 14: simulated continuous classifier comparison with rocfit (14a exact rocreg ML, 14b timeout-guarded rocfit/rocplot)

wiedat2b_path <- function() {
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-base", "data")
  path <- file.path(data_dir, "wiedat2b.dta")
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- "https://research.fredhutch.org/content/dam/research/diagnostic-biomarkers-center/datasets/wiedat2b.dta"
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    utils::download.file(url, destfile = path, mode = "wb", quiet = TRUE)
  }
  path
}

test_that("rocreg: manual example 1 (nonparametric AUC and stored results)", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "list disease rating in 1/9",
      'roctab disease rating, graph aspectratio(1) name(a) nodraw title("roctab")',
      "quietly rocreg disease rating",
      'rocregplot, name(b) nodraw legend(off) title("rocreg")',
      "graph combine a b",
      "roctab disease rating, summary",
      'display "EX1_RT_AREA=" r(area)',
      'display "EX1_RT_SE=" r(se)',
      "rocreg disease rating, tiecorrected bseed(29092)",
      'display "EX1_N=" e(N)',
      'display "EX1_RANK=" e(rank)',
      'display "EX1_LEVEL=" e(level)',
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_REFVAR=" e(refvar)',
      'display "EX1_CLASSVARS=" e(classvars)',
      'display "EX1_PVC=" e(pvc)',
      'display "EX1_TIECORR=" e(tiecorrected)',
      'display "EX1_AUC=" e(auc)',
      'display "EX1_BREPS=" e(breps)',
      'display "EX1_VCE=" e(vce)',
      'display "EX1_PROPS=" e(properties)',
      "matrix B = e(b)",
      'display "EX1_B1=" B[1,1]',
      "matrix V = e(V)",
      'display "EX1_V11=" V[1,1]',
      "matrix SE = e(se)",
      'display "EX1_SE1=" SE[1,1]',
      "matrix BIAS = e(bias)",
      'display "EX1_BIAS1=" BIAS[1,1]'
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307\\s+0\\.83295\\s+0\\.95339")
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s+=\\s+109")
  expect_manual_output_match(res, "Replications\\s+=\\s+1,000")
  expect_manual_output_match(res, "Nonparametric\\s+ROC\\s+estimation")
  expect_manual_output_match(res, "Control\\s+standardization:\\s+empirical,\\s+corrected\\s+for\\s+ties")
  # Exact AUC (.8931711); PRNG slack only for bootstrap bias/SE/z/CI.
  expect_manual_row_approx(
    res,
    "^\\s*AUC\\s+",
    c(0.8931711, 0.0010376, 0.0309808, 28.83, 0.000, 0.8324498, 0.9538923),
    tol = c(1e-6, 0.005, 0.005, 1.0, 1e-3, 0.015, 0.015),
    label = "rocreg ex1 boot"
  )

  # Stored results (Stata 19 rrocreg Stored results, nonparametric)
  expect_equal(manual_num(res, "EX1_N"), 109)
  expect_equal(manual_num(res, "EX1_RANK"), 1)
  expect_equal(manual_num(res, "EX1_LEVEL"), 95)
  expect_identical(manual_tag(res, "EX1_CMD"), "rocreg")
  expect_identical(manual_tag(res, "EX1_REFVAR"), "disease")
  expect_identical(manual_tag(res, "EX1_CLASSVARS"), "rating")
  expect_identical(manual_tag(res, "EX1_PVC"), "empirical")
  expect_identical(manual_tag(res, "EX1_TIECORR"), "tiecorrected")
  expect_equal(manual_num(res, "EX1_RT_AREA"), 0.8931711, tolerance = 1e-6)
  expect_equal(manual_num(res, "EX1_RT_SE"), 0.0307, tolerance = 1e-4)
  expect_equal(manual_num(res, "EX1_BREPS"), 1000)
  expect_identical(manual_tag(res, "EX1_VCE"), "bootstrap")
  expect_identical(manual_tag(res, "EX1_PROPS"), "b V")
  expect_equal(manual_num(res, "EX1_B1"), 0.8931711, tolerance = 1e-6)
  expect_equal(manual_num(res, "EX1_V11"), 0.0309808^2, tolerance = 2e-4)
  expect_equal(manual_num(res, "EX1_SE1"), 0.0309808, tolerance = 0.005)
  expect_equal(manual_num(res, "EX1_BIAS1"), 0.0010376, tolerance = 0.005)
})

test_that("rocreg: manual example 2 (nonparametric AUC, multiple classifiers)", {
  res <- run_manual_example(
    c(
      'use "ct.dta", clear',
      "list in 1/7, sep(0)",
      'use "ct2.dta", clear',
      "roccomp status mod1 mod2 mod3, summary",
      "rocreg status mod1 mod2 mod3, tiecorrected bseed(38038) nodots",
      'display "EX2_CLASSVARS=" e(classvars)',
      'display "EX2_RANK=" e(rank)',
      "matrix B = e(b)",
      'display "EX2_B1=" B[1,1]',
      'display "EX2_B2=" B[1,2]',
      'display "EX2_B3=" B[1,3]',
      "matrix SE = e(se)",
      'display "EX2_SE1=" SE[1,1]',
      'display "EX2_SE2=" SE[1,2]',
      'display "EX2_SE3=" SE[1,3]'
    ),
    data = c("ct", "ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # roccomp summary (manual p. 12)
  expect_manual_row_approx(res, "^\\s*mod1\\s+", c(112, 0.8828, 0.0317, 0.82067, 0.94498), tol = 1e-4, label = "roccomp mod1")
  expect_manual_row_approx(res, "^\\s*mod2\\s+", c(112, 0.9302, 0.0256, 0.88005, 0.98042), tol = 1e-4, label = "roccomp mod2")
  expect_manual_row_approx(res, "^\\s*mod3\\s+", c(112, 0.9240, 0.0241, 0.87670, 0.97132), tol = 1e-4, label = "roccomp mod3")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*6\\.54\\s+Prob>chi2\\s*=\\s*0\\.0381")

  # rocreg multiple classifiers (manual p. 13): exact AUCs for all 3 modalities
  expect_identical(manual_tag(res, "EX2_CLASSVARS"), "mod1 mod2 mod3")
  expect_equal(manual_num(res, "EX2_RANK"), 3)
  expect_equal(manual_num(res, "EX2_B1"), 0.8828225, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX2_B2"), 0.9302363, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX2_B3"), 0.9240102, tolerance = 1e-5)
  # Bootstrap SEs (PRNG slack only)
  expect_equal(manual_num(res, "EX2_SE1"), 0.0318564, tolerance = 0.005)
  expect_equal(manual_num(res, "EX2_SE2"), 0.0257043, tolerance = 0.005)
  expect_equal(manual_num(res, "EX2_SE3"), 0.0240864, tolerance = 0.005)
  # Equality test p-value (PRNG slack on bootstrap Wald test)
  expect_manual_row_approx(res, "^\\s*P-value:\\s+", c(0.0339546), tol = 0.02, label = "ex2 eq pval")
})

test_that("rocreg: manual example 3 (roc, invroc, pauc with bootcc)", {
  wpath <- wiedat2b_path()
  expect_true(file.exists(wpath))
  res <- run_manual_example(
    c(
      'use "wiedat2b.dta", clear',
      "list in 1/5",
      "rocreg d y1 y2, roc(.7) bseed(8378923) bootcc nodots",
      'display "EX3_N=" e(N)',
      'display "EX3_N_STRATA=" e(N_strata)',
      'display "EX3_BREPS=" e(breps)',
      'display "EX3_BOOTCC=" e(bootcc)',
      'display "EX3_ROC=" e(roc)',
      "matrix B_R7 = e(b)",
      'display "EX3_R7_Y1=" B_R7[1,1]',
      'display "EX3_R7_Y2=" B_R7[1,2]',
      "rocregplot, plot1opts(msymbol(i)) plot2opts(msymbol(i))",
      "rocreg d y1 y2, roc(.2) bseed(8378923) bootcc nodots",
      "matrix B_R2 = e(b)",
      'display "EX3_R2_Y1=" B_R2[1,1]',
      'display "EX3_R2_Y2=" B_R2[1,2]',
      "rocregplot, plot1opts(msymbol(i)) plot2opts(msymbol(i))",
      "rocreg d y1 y2, invroc(.6) bseed(8378923) bootcc nodots",
      'display "EX3_INVROC=" e(invroc)',
      "matrix B_I6 = e(b)",
      'display "EX3_I6_Y1=" B_I6[1,1]',
      'display "EX3_I6_Y2=" B_I6[1,2]',
      "rocregplot, plot1opts(msymbol(i)) plot2opts(msymbol(i))",
      "rocreg d y1 y2, pauc(.5) bseed(8378923) bootcc nodots",
      'display "EX3_PAUC=" e(pauc)',
      "matrix B_P5 = e(b)",
      'display "EX3_P5_Y1=" B_P5[1,1]',
      'display "EX3_P5_Y2=" B_P5[1,2]'
    ),
    data = c("wiedat2b")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX3_N"), 141)
  expect_equal(manual_num(res, "EX3_N_STRATA"), 2)
  expect_equal(manual_num(res, "EX3_BREPS"), 1000)
  expect_identical(manual_tag(res, "EX3_BOOTCC"), "bootcc")
  expect_match(manual_tag(res, "EX3_ROC"), "\\.7|0\\.7")
  expect_match(manual_tag(res, "EX3_INVROC"), "\\.6|0\\.6")
  expect_match(manual_tag(res, "EX3_PAUC"), "\\.5|0\\.5")

  # Exact nonparametric point estimates (manual p. 15-19)
  expect_equal(manual_num(res, "EX3_R7_Y1"), 0.9222222, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_R7_Y2"), 0.8888889, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_R2_Y1"), 0.7777778, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_R2_Y2"), 0.4888889, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_I6_Y1"), 0, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_I6_Y2"), 0.254902, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_P5_Y1"), 0.3932462, tolerance = 1e-5)
  expect_equal(manual_num(res, "EX3_P5_Y2"), 0.2496732, tolerance = 1e-5)

  # Equality tests across classifiers (manual p. 15-19, PRNG slack on bootstrap Wald).
  # Lookahead ensures we match Stata's 2-column `rate  P-value` table, not the coefficient row.
  expect_manual_row_approx(res, "^\\s*\\.7\\s+(?=(?:\\d+(?:\\.\\d*)?|\\.\\d+)\\s*$)", c(0.5537371), tol = 0.05, label = "ex3 roc(.7) eq pval")
  expect_manual_row_approx(res, "^\\s*\\.2\\s+(?=(?:\\d+(?:\\.\\d*)?|\\.\\d+)\\s*$)", c(0.0461582), tol = 0.02, label = "ex3 roc(.2) eq pval")
  expect_manual_row_approx(res, "^\\s*\\.6\\s+(?=(?:\\d+(?:\\.\\d*)?|\\.\\d+)\\s*$)", c(0.0010863), tol = 0.005, label = "ex3 invroc(.6) eq pval")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+(?=(?:\\d+(?:\\.\\d*)?|\\.\\d+)\\s*$)", c(0.001023), tol = 0.005, label = "ex3 pauc(.5) eq pval")
})

test_that("rocreg: manual example 4 (linear covariate adjustment, nobootstrap)", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "list in 1/5",
      "rocreg d y1, ctrlcov(male currage) ctrlmodel(linear) cluster(id) nobootstrap",
      'display "EX4_N=" e(N)',
      'display "EX4_AUC=" e(b)[1,1]',
      'display "EX4_NOBOOT=" e(nobootstrap)',
      'display "EX4_CTRLMODEL=" e(ctrlmodel)',
      'display "EX4_CTRLCOV=" e(ctrlcov)',
      'display "EX4_CLUSTVAR=" e(clustvar)',
      "rocregplot",
      "confirm variable _fpr_y1 _roc_y1",
      "rename _fpr_y1 o_fpr_y1",
      "rename _roc_y1 o_roc_y1",
      'label variable o_roc_y1 "Covariate adjusted"',
      "rocreg d y1, cluster(id) nobootstrap",
      'display "EX4M_N=" e(N)',
      'display "EX4M_AUC=" e(b)[1,1]',
      'label variable _roc_y1 "Marginal"',
      'label variable o_fpr_y1 "False-positive rate for y1"',
      "twoway line _roc_y1 _fpr_y1, sort(_fpr_y1 _roc_y1) connect(J) || line o_roc_y1 o_fpr_y1, sort(o_fpr_y1 o_roc_y1) connect(J) lpattern(dash) aspectratio(1) legend(cols(1))"
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Covariate-adjusted model (manual p. 21): obs=5,056, AUC=.6293994
  expect_equal(manual_num(res, "EX4_N"), 5056)
  expect_equal(manual_num(res, "EX4_AUC"), 0.6293994, tolerance = 1e-5)
  expect_identical(manual_tag(res, "EX4_NOBOOT"), "nobootstrap")
  expect_identical(manual_tag(res, "EX4_CTRLMODEL"), "linear")
  expect_identical(manual_tag(res, "EX4_CTRLCOV"), "male currage")
  expect_identical(manual_tag(res, "EX4_CLUSTVAR"), "id")

  # Marginal unadjusted model (manual p. 23): obs=5,058, AUC=.6279645
  expect_equal(manual_num(res, "EX4M_N"), 5058)
  expect_equal(manual_num(res, "EX4M_AUC"), 0.6279645, tolerance = 1e-5)
})

test_that("rocreg: manual example 5 (covariate stratification and pvc(normal))", {
  res <- run_manual_example(
    c(
      'use "dp.dta", clear',
      "list in 1/10",
      "rocreg d nsnr, ctrlcov(xf xl) cluster(id) nobootstrap",
      'display "EX5E_N=" e(N)',
      'display "EX5E_AUC=" e(b)[1,1]',
      'display "EX5E_PVC=" e(pvc)',
      "rocregplot, title(Empirical FPR) name(a) nodraw",
      "rocreg d nsnr, pvc(normal) ctrlcov(xf xl) cluster(id) nobootstrap",
      'display "EX5N_N=" e(N)',
      'display "EX5N_AUC=" e(b)[1,1]',
      'display "EX5N_PVC=" e(pvc)',
      "rocregplot, title(Normal FPR) name(b) nodraw",
      "graph combine a b, xsize(5)"
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Manual p. 25
  expect_equal(manual_num(res, "EX5E_N"), 1848)
  expect_equal(manual_num(res, "EX5E_AUC"), 0.9264192, tolerance = 1e-5)
  expect_identical(manual_tag(res, "EX5E_PVC"), "empirical")
  expect_equal(manual_num(res, "EX5N_N"), 1848)
  expect_equal(manual_num(res, "EX5N_AUC"), 0.9309901, tolerance = 1e-5)
  expect_identical(manual_tag(res, "EX5N_PVC"), "normal")
})

test_that("rocreg: manual example 6 (parametric probit, linear ctrlcov)", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1) nodots",
      'display "EX6_N=" e(N)',
      'display "EX6_N_CLUST=" e(N_clust)',
      'display "EX6_BREPS=" e(breps)',
      'display "EX6_PROBIT=" e(probit)',
      'display "EX6_CTRLMODEL=" e(ctrlmodel)',
      'display "EX6_ROCCOV=" e(roccov)',
      'display "EX6_CLUSTVAR=" e(clustvar)',
      'display "EX6_CONS=" _b[_cons]',
      'display "EX6_AGE=" _b[currage]',
      'display "EX6_SLOPE=" [probit]_b[_cons]'
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "nnhs2y1.dta")),
              info = "bsave(nnhs2y1) should create nnhs2y1.dta")
  expect_equal(manual_num(res, "EX6_N"), 5056)
  expect_equal(manual_num(res, "EX6_N_CLUST"), 2741)
  expect_equal(manual_num(res, "EX6_BREPS"), 1000)
  expect_identical(manual_tag(res, "EX6_PROBIT"), "probit")
  expect_identical(manual_tag(res, "EX6_CTRLMODEL"), "linear")
  expect_identical(manual_tag(res, "EX6_ROCCOV"), "currage")
  expect_identical(manual_tag(res, "EX6_CLUSTVAR"), "id")
  expect_equal(manual_num(res, "EX6_CONS"), -1.272505, tolerance = 1e-4)
  expect_equal(manual_num(res, "EX6_AGE"), 0.0448228, tolerance = 1e-4)
  expect_equal(manual_num(res, "EX6_SLOPE"), 0.9372393, tolerance = 1e-4)
  # Exact point estimates (manual p. 27)
  expect_manual_row_approx(res, "^\\s*(?:i:)?_cons\\s+", c(-1.272505), tol = 1e-4, label = "ex6 i:_cons")
  expect_manual_row_approx(res, "^\\s*(?:i:)?currage\\s+", c(0.0448228), tol = 1e-4, label = "ex6 currage")
  expect_manual_row_approx(res, "^\\s*(?:s:)?_cons\\s+", c(0.9372393), tol = 1e-4, label = "ex6 s:_cons")
})

test_that("rocreg: manual example 7 (parametric probit, ctrlfprall, nobstrata)", {
  res <- run_manual_example(
    c(
      'use "dp.dta", clear',
      "rocreg d nsnr, probit ctrlcov(xf xl) roccov(xf xl xd) ctrlfprall cluster(id) nobstrata bseed(156385) breps(50) bsave(nsnrf)",
      'display "EX7_N=" e(N)',
      'display "EX7_BREPS=" e(breps)',
      'display "EX7_N_CLUST=" e(N_clust)',
      'display "EX7_NOBSTRATA=" e(nobstrata)'
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "nsnrf.dta")),
              info = "bsave(nsnrf) should create nsnrf.dta")
  expect_equal(manual_num(res, "EX7_N"), 1848)
  expect_equal(manual_num(res, "EX7_BREPS"), 50)
  expect_equal(manual_num(res, "EX7_N_CLUST"), 208)
  expect_identical(manual_tag(res, "EX7_NOBSTRATA"), "nobstrata")
  # Manual p. 29 point estimates
  expect_manual_row_approx(res, "^\\s*(?:i:)?_cons\\s+", c(3.247872), tol = 1e-3, label = "ex7 _cons")
  expect_manual_row_approx(res, "^\\s*(?:i:)?xf\\s+", c(0.0502557), tol = 1e-3, label = "ex7 xf")
  expect_manual_row_approx(res, "^\\s*(?:i:)?xl\\s+", c(-0.4327223), tol = 1e-3, label = "ex7 xl")
  expect_manual_row_approx(res, "^\\s*(?:i:)?xd\\s+", c(0.4431764), tol = 1e-3, label = "ex7 xd")
  expect_manual_row_approx(res, "^\\s*(?:s:)?_cons\\s+", c(1.032657), tol = 1e-3, label = "ex7 s:_cons")
})

test_that("rocreg: manual example 8 (marginal probit vs rocfit)", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocfit disease rating, nolog",
      "rocreg disease rating, probit ctrlfprall bseed(8574309) nodots"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # rocfit (manual p. 30)
  expect_manual_output_match(res, "Goodness-of-fit chi2\\(2\\)\\s*=\\s*0\\.21")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.9006")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-123\\.64855")
  expect_manual_row_approx(res, "^\\s*intercept\\s+", c(1.656782, 0.310456), tol = 1e-4, label = "ex8 rocfit int")
  expect_manual_row_approx(res, "^\\s*slope \\(\\*\\)\\s+", c(0.713002, 0.215882), tol = 1e-4, label = "ex8 rocfit slope")
  expect_manual_row_approx(res, "^\\s*/cut1\\s+", c(0.169768, 0.165307), tol = 1e-4, label = "ex8 rocfit cut1")
  expect_manual_row_approx(res, "^\\s*/cut4\\s+", c(1.797938, 0.299581), tol = 1e-4, label = "ex8 rocfit cut4")
  expect_manual_row_approx(res, "^\\s*ROC area\\s+", c(0.911331, 0.029506), tol = 1e-4, label = "ex8 rocfit auc")
  expect_manual_row_approx(res, "^\\s*delta\\(m\\)\\s+", c(2.323671, 0.502370), tol = 1e-4, label = "ex8 rocfit delta(m)")
  expect_manual_row_approx(res, "^\\s*d\\(e\\)\\s+", c(1.934361, 0.257187), tol = 1e-4, label = "ex8 rocfit d(e)")
  expect_manual_row_approx(res, "^\\s*d\\(a\\)\\s+", c(1.907771, 0.259822), tol = 1e-4, label = "ex8 rocfit d(a)")
  # rocreg probit (manual p. 31)
  expect_manual_row_approx(res, "^\\s*(?:i:)?_cons\\s+", c(1.635041), tol = 1e-3, label = "ex8 rocreg int")
  expect_manual_row_approx(res, "^\\s*(?:s:)?_cons\\s+", c(0.6951252), tol = 1e-3, label = "ex8 rocreg slope")
  expect_manual_row_approx(res, "^\\s*AUC\\s+", c(0.9102903, 0.0300486), tol = c(1e-3, 0.005), label = "ex8 rocreg auc")
})

test_that("rocreg: manual example 9 (marginal probit, multiple classifiers vs roccomp)", {
  res <- run_manual_example(
    c(
      'use "ct2.dta", clear',
      "roccomp status mod1 mod2 mod3, summary binormal",
      'roccomp status mod1 mod2 mod3, summary binormal graph aspectratio(1) plot1opts(connect(i) msymbol(o)) plot2opts(connect(i) msymbol(s)) plot3opts(connect(i) msymbol(t)) legend(label(1 "Modality 1") label(3 "Modality 2") label(5 "Modality 3") label(2 "Modality 1 fit") label(4 "Modality 2 fit") label(6 "Modality 3 fit") order(1 3 5 2 4 6) pos(6)) title(roccomp) name(a) nodraw',
      "rocreg status mod1 mod2 mod3, probit ctrlfprall bseed(867340912) nodots",
      "rocregplot, title(rocreg) nodraw name(b) plot1opts(msymbol(o)) plot2opts(msymbol(s)) plot3opts(msymbol(t))",
      "graph combine a b, xsize(5)"
    ),
    data = c("ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # roccomp binormal (manual p. 32)
  expect_manual_row_approx(res, "^\\s*mod1\\s+", c(112, 0.8945, 0.0305), tol = 1e-4, label = "ex9 roccomp mod1")
  expect_manual_row_approx(res, "^\\s*mod2\\s+", c(112, 0.9382, 0.0264), tol = 1e-4, label = "ex9 roccomp mod2")
  expect_manual_row_approx(res, "^\\s*mod3\\s+", c(112, 0.9376, 0.0223), tol = 1e-4, label = "ex9 roccomp mod3")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*8\\.27\\s+Prob>chi2\\s*=\\s*0\\.0160")
  # rocreg probit multiple classifiers (manual p. 32-33)
  expect_manual_row_approx(res, "^\\s*(?:i:)?_cons\\s+", c(1.726034), tol = 1e-3, label = "ex9 mod1 int")
  expect_manual_row_approx(res, "^\\s*AUC\\s+", c(0.8927007), tol = 1e-3, label = "ex9 mod1 auc")
  expect_manual_row_approx(res, "^\\s*AUC\\s+", c(0.938734), tol = 1e-3, label = "ex9 mod2 auc")
  expect_manual_row_approx(res, "^\\s*AUC\\s+", c(0.9368321), tol = 1e-3, label = "ex9 mod3 auc")
  expect_manual_row_approx(res, "^\\s*P-value:\\s+", c(0.0599896), tol = 0.02, label = "ex9 eq pval")
})

test_that("rocreg: manual example 10 (ML ROC, single classifier)", {
  res <- run_manual_example(
    c(
      'use "dp.dta", clear',
      "rocreg d nsnr, ctrlcov(xf xl) roccov(xf xl xd) probit ml cluster(id) nolog",
      'display "EX10_N=" e(N)',
      'display "EX10_N_CLUST=" e(N_clust)',
      'display "EX10_ML=" e(ml)',
      'display "EX10_VCE=" e(vce)',
      'display "EX10_PVC=" e(pvc)'
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX10_N"), 1848)
  expect_equal(manual_num(res, "EX10_N_CLUST"), 208)
  expect_identical(manual_tag(res, "EX10_ML"), "ml")
  expect_identical(manual_tag(res, "EX10_VCE"), "cluster")
  expect_identical(manual_tag(res, "EX10_PVC"), "normal")
  # Manual p. 36 covariate control adjustment model (casecov/casesd/ctrlcov/ctrlsd)
  expect_manual_row_approx(res, "^\\s*xf\\s+", c(0.4690907, 0.1408683), tol = 1e-4, label = "ex10 casecov xf")
  expect_manual_row_approx(res, "^\\s*xl\\s+", c(-3.187785, 0.8976521), tol = 1e-4, label = "ex10 casecov xl")
  expect_manual_row_approx(res, "^\\s*xd\\s+", c(3.042998, 0.3569756), tol = 1e-4, label = "ex10 casecov xd")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(23.48064, 5.692069), tol = 1e-3, label = "ex10 casecov _cons")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(7.979708, 0.354936), tol = 1e-4, label = "ex10 casesd _cons")
  expect_manual_row_approx(res, "^\\s*xf\\s+", c(-0.1447499, 0.0615286), tol = 1e-4, label = "ex10 ctrlcov xf")
  expect_manual_row_approx(res, "^\\s*xl\\s+", c(-0.8631348, 0.2871976), tol = 1e-4, label = "ex10 ctrlcov xl")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.109477, 1.964004), tol = 1e-4, label = "ex10 ctrlcov _cons")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(7.731203, 0.3406654), tol = 1e-4, label = "ex10 ctrlsd _cons")
  # Manual p. 36 ML ROC Model estimates
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(2.942543, 0.7569821), tol = 1e-4, label = "ex10 i_cons")
  expect_manual_row_approx(res, "^\\s*xf\\s+", c(0.0587854, 0.0175654), tol = 1e-4, label = "ex10 xf")
  expect_manual_row_approx(res, "^\\s*xl\\s+", c(-0.3994865, 0.1171914), tol = 1e-4, label = "ex10 xl")
  expect_manual_row_approx(res, "^\\s*xd\\s+", c(0.381342, 0.0449319), tol = 1e-4, label = "ex10 xd")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.9688578, 0.0623476), tol = 1e-4, label = "ex10 s_cons")
})

test_that("rocreg: manual example 11 (ML ROC, multiple classifiers)", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "rocreg d y1 y2, probit ml ctrlcov(currage male) roccov(currage) cluster(id) nolog",
      'display "EX11_N=" e(N)',
      'display "EX11_N_CLUST=" e(N_clust)',
      'display "EX11_VCE=" e(vce)'
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX11_N"), 5056)
  expect_equal(manual_num(res, "EX11_N_CLUST"), 2741)
  expect_identical(manual_tag(res, "EX11_VCE"), "cluster")
  # Manual p. 38 covariate control adjustment point estimates (y1 & y2)
  expect_manual_row_approx(res, "^\\s*currage\\s+", c(0.494211), tol = 1e-4, label = "ex11 y1 casecov currage")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(8.49794), tol = 1e-4, label = "ex11 y1 casesd")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(7.749156), tol = 1e-4, label = "ex11 y1 ctrlsd")
  expect_manual_row_approx(res, "^\\s*currage\\s+", c(0.5729861), tol = 1e-4, label = "ex11 y2 casecov currage")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(9.723858), tol = 1e-4, label = "ex11 y2 casesd")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(6.986167), tol = 1e-4, label = "ex11 y2 ctrlsd")
  # Manual p. 39 ROC Model table (point estimates and cluster-robust SEs)
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(-1.765608, 1.105393), tol = 1e-4, label = "ex11 y1 i_cons")
  expect_manual_row_approx(res, "^\\s*currage\\s+", c(0.0581566, 0.0290177), tol = 1e-4, label = "ex11 y1 currage")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.9118864, 0.0586884), tol = 1e-4, label = "ex11 y1 s_cons")
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(-1.877825, 0.905174), tol = 1e-4, label = "ex11 y2 i_cons")
  expect_manual_row_approx(res, "^\\s*currage\\s+", c(0.0589258, 0.0235849), tol = 1e-4, label = "ex11 y2 currage")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.7184563, 0.0565517), tol = 1e-4, label = "ex11 y2 s_cons")
})

test_that("rocreg: manual example 12 (ML ROC, marginal model without nolog)", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "rocreg disease rating, probit ml",
      'display "EX12_N=" e(N)',
      'display "EX12_LL=" e(ll)',
      'display "EX12_ML=" e(ml)',
      'display "EX12_PVC=" e(pvc)',
      'display "EX12_VCE=" e(vce)',
      'display "EX12_CTRLMODEL=" e(ctrlmodel)'
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Stata 19 Stored results for parametric ML rocreg
  expect_equal(manual_num(res, "EX12_N"), 109)
  # Independent R check for continuous normal LL on hanley.dta
  # (manual p. 40 erroneously repeated rocfit's discrete LL -123.64855).
  h <- as.data.frame(haven::read_dta(manual_data_path("hanley")))
  y0 <- h$rating[h$disease == 0]; y1 <- h$rating[h$disease == 1]
  s0 <- sqrt(mean((y0 - mean(y0))^2)); s1 <- sqrt(mean((y1 - mean(y1))^2))
  ll_ref <- sum(dnorm(y0, mean(y0), s0, log = TRUE)) + sum(dnorm(y1, mean(y1), s1, log = TRUE))
  expect_equal(manual_num(res, "EX12_LL"), ll_ref, tolerance = 1e-5)
  expect_identical(manual_tag(res, "EX12_ML"), "ml")
  expect_identical(manual_tag(res, "EX12_PVC"), "normal")
  expect_identical(manual_tag(res, "EX12_CTRLMODEL"), "linear")
  expect_false(identical(manual_tag(res, "EX12_VCE"), "bootstrap"),
               info = "ML rocreg must use analytical ML SEs, not bootstrap")
  # Manual p. 40-41 exact ML estimates (control model + ROC model)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.3357, 0.2334285), tol = 1e-4, label = "ex12 casecov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.117131, 0.1106124), tol = 1e-4, label = "ex12 casesd")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.017241, 0.1732589), tol = 1e-4, label = "ex12 ctrlcov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.319501, 0.1225125), tol = 1e-4, label = "ex12 ctrlsd")
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(2.090802, 0.2941411), tol = 1e-4, label = "ex12 i_cons")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(1.181151, 0.1603263), tol = 1e-4, label = "ex12 s_cons")
  expect_manual_row_approx(res, "^\\s*auc\\s+", c(0.9116494, 0.0261658), tol = 1e-4, label = "ex12 auc")
})

test_that("rocreg: manual example 13 (ML ROC, marginal multiple classifiers)", {
  res <- run_manual_example(
    c(
      'use "ct2.dta", clear',
      "rocreg status mod1 mod2 mod3, probit ml",
      'display "EX13_N=" e(N)',
      'display "EX13_VCE=" e(vce)',
      "rocregplot, title(rocreg) nodraw name(b) plot1opts(msymbol(o)) plot2opts(msymbol(s)) plot3opts(msymbol(t))"
    ),
    data = c("ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX13_N"), 112)
  expect_identical(manual_tag(res, "EX13_VCE"), "robust")
  # Manual p. 42-43 control model point estimates
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.118135), tol = 1e-4, label = "ex13 mod1 casecov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.659642), tol = 1e-4, label = "ex13 mod2 casecov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.353768), tol = 1e-4, label = "ex13 mod3 casecov")
  # Manual p. 43 exact ML ROC Model estimates and SEs
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(1.81646, 0.3144804), tol = 1e-4, label = "ex13 mod1 i_cons")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.9627801, 0.1364084), tol = 1e-4, label = "ex13 mod1 s_cons")
  expect_manual_row_approx(res, "^\\s*auc\\s+", c(0.904657, 0.0343518), tol = 1e-4, label = "ex13 mod1 auc")
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(2.064189, 0.3267274), tol = 1e-4, label = "ex13 mod2 i_cons")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.6533582, 0.1015043), tol = 1e-4, label = "ex13 mod2 s_cons")
  expect_manual_row_approx(res, "^\\s*auc\\s+", c(0.9580104, 0.0219713), tol = 1e-4, label = "ex13 mod2 auc")
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(2.058643, 0.2890211), tol = 1e-4, label = "ex13 mod3 i_cons")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(0.8086932, 0.1163628), tol = 1e-4, label = "ex13 mod3 s_cons")
  expect_manual_row_approx(res, "^\\s*auc\\s+", c(0.9452805, 0.0236266), tol = 1e-4, label = "ex13 mod3 auc")
  expect_manual_row_approx(res, "^\\s*P-value:\\s+", c(0.0808808), tol = 1e-3, label = "ex13 eq pval")
})

test_that("rocreg: manual example 14a (ML ROC on simulated data, exact PRNG)", {
  res <- run_manual_example(c(
    "clear",
    "set seed 8675309",
    "set obs 500",
    "generate d = runiform() < .25",
    "quietly generate double epsilon = 3*invnormal(runiform()) if d == 0",
    "quietly replace epsilon = 2*invnormal(runiform()) if d == 1",
    "quietly generate double x = 1 + d*5 + epsilon",
    "rocreg d x, probit ml nolog",
    'display "EX14_N=" e(N)'
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EX14_N"), 500)
  # Exact manual p. 45 estimates (Dodo matches Stata 19 kiss64 PRNG)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(4.823931, 0.2305469), tol = 1e-4, label = "ex14 casecov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.926652, 0.1204158), tol = 1e-4, label = "ex14 casesd")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.14378, 0.155409), tol = 1e-4, label = "ex14 ctrlcov")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.99742, 0.1098907), tol = 1e-4, label = "ex14 ctrlsd")
  expect_manual_row_approx(res, "^\\s*i_cons\\s+", c(2.503789, 0.1969952), tol = 1e-4, label = "ex14 i_cons")
  expect_manual_row_approx(res, "^\\s*s_cons\\s+", c(1.555766, 0.1127296), tol = 1e-4, label = "ex14 s_cons")
  expect_manual_row_approx(res, "^\\s*auc\\s+", c(0.912102, 0.0123921), tol = 1e-4, label = "ex14 auc")
})

ex14_rocfit_script <- function() {
  c(
    "clear",
    "set seed 8675309",
    "set obs 500",
    "generate d = runiform() < .25",
    "quietly generate double epsilon = 3*invnormal(runiform()) if d == 0",
    "quietly replace epsilon = 2*invnormal(runiform()) if d == 1",
    "quietly generate double x = 1 + d*5 + epsilon",
    "rocreg d x, probit ml nolog",
    "rocfit d x, continuous(10) nolog",
    "rocplot, plotopts(msymbol(i)) lineopts(lpattern(dash)) norefline addplot(line _roc_x _fpr_x, sort(_fpr_x _roc_x) lpattern(solid)) aspectratio(1) legend(off)"
  )
}

test_that("rocreg: manual example 14b (rocfit continuous + rocplot, timeout-guarded)", {
  dodo_bin <- Sys.getenv("DODO_BIN", unset = "")
  if (!nzchar(dodo_bin)) dodo_bin <- file.path(rhea::repo_root(), "target", "release", "dodo")
  wd <- tempfile("dodo-manual-ex14-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  script_path <- file.path(wd, "test.do")
  writeLines(ex14_rocfit_script(), script_path)
  # Timeout-guarded because rocfit d x, continuous(10) currently hangs in Dodo.
  out <- suppressWarnings(system2(
    "timeout",
    c("10", dodo_bin, "run", "--allow-gui-noop", script_path),
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  out_text <- paste(out, collapse = "\n")
  expect_false(status == 124L, info = paste("Example 14b timed out after 10s:\n", out_text))
  expect_identical(as.integer(status), 0L, info = out_text)
  # Manual p. 46 rocfit estimates
  res_obj <- list(lines = out, output = out_text)
  expect_manual_row_approx(res_obj, "^\\s*intercept\\s+", c(2.647297, 0.277012), tol = 1e-4, label = "ex14b rocfit int")
  expect_manual_row_approx(res_obj, "^\\s*slope \\(\\*\\)\\s+", c(1.670103, 0.195433), tol = 1e-4, label = "ex14b rocfit slope")
  expect_manual_row_approx(res_obj, "^\\s*ROC area\\s+", c(0.913079, 0.012942), tol = 1e-4, label = "ex14b rocfit auc")
})
