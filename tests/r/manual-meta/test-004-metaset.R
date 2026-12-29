# Stata 19 Meta-Analysis Reference Manual — meta set
# https://www.stata.com/manuals/metametaset.pdf
#
# Examples 1-5: generic ES+SE, ES+CI (95% & 90% civarlevel), models/methods
# (dlaird, fixed, common + meta bias error), display labels/level/nometashow,
# and studysize().

test_that("meta set example 1: declaring effect sizes and standard errors", {
  res <- run_manual_example(
    c(
      'use "metaset.dta", clear',
      'display "SET_SEC"',
      "meta set es se",
      'display "SUM_SEC"',
      "meta summarize",
      'display "RES_THETA=" r(theta)',
      'display "RES_TAU2=" r(tau2)',
      'display "RES_I2=" r(I2)',
      'display "RES_H2=" r(H2)',
      'display "RES_Q=" r(Q)',
      'display "RES_DFQ=" r(df_Q)',
      'display "RES_PQ=" r(p_Q)',
      'display "RES_Z=" r(z)',
      'display "RES_P=" r(p)',
      'display "RES_N=" r(N)'
    ),
    data = "metaset"
  )

  expect_identical(res$status, 0L, info = res$output)

  set_sec <- manual_section(res, "SET_SEC", "SUM_SEC")
  expect_manual_output_match(set_sec, "No\\. of studies:\\s+10")
  expect_manual_output_match(set_sec, "Study label:\\s+Generic")
  expect_manual_output_match(set_sec, "Study size:\\s+N/A")
  expect_manual_output_match(set_sec, "Type:\\s+<generic>")
  expect_manual_output_match(set_sec, "Label:\\s+Effect size")
  expect_manual_output_match(set_sec, "Variable:\\s+es")
  expect_manual_output_match(set_sec, "Std\\. err\\.:\\s+se")
  expect_manual_output_match(set_sec, "CI:\\s+\\[_meta_cil,\\s*_meta_ciu\\]")
  expect_manual_output_match(set_sec, "CI level:\\s+95%")
  expect_manual_output_match(set_sec, "Model:\\s+Random effects")
  expect_manual_output_match(set_sec, "Method:\\s+REML")

  sum_sec <- manual_section(res, "SUM_SEC")
  expect_manual_output_match(sum_sec, "Number of studies\\s+=\\s+10")
  expect_manual_output_match(sum_sec, "tau2\\s+=\\s+0\\.0157")
  expect_manual_output_match(sum_sec, "I2 \\(%\\)\\s+=\\s+5\\.30")
  expect_manual_output_match(sum_sec, "H2\\s+=\\s+1\\.06")
  expect_manual_row_approx(sum_sec, "^\\s*Study 1\\s+", c(1.480, -0.352, 3.311, 2.30), tol = 1e-2)
  expect_manual_row_approx(sum_sec, "^\\s*Study 4\\s+", c(1.001, 0.750, 1.252, 63.77), tol = 1e-2)
  expect_manual_row_approx(sum_sec, "^\\s*Study 10\\s+", c(1.805, -0.151, 3.761, 2.02), tol = 1e-2)
  expect_manual_row_approx(sum_sec, "^\\s*theta\\s+", c(1.138, 0.857, 1.418), tol = 1e-3)
  expect_manual_output_match(sum_sec, "Test of theta = 0:\\s+z =\\s+7\\.95\\s+Prob > \\|z\\| =\\s+0\\.0000")
  expect_manual_output_match(sum_sec, "Test of homogeneity:\\s+Q = chi2\\(9\\) =\\s+6\\.34\\s+Prob > Q =\\s+0\\.7054")

  expect_manual_num_approx(res, "RES_THETA", 1.138, tol = 1e-3)
  expect_manual_num_approx(res, "RES_TAU2", 0.0157, tol = 5e-4)
  expect_manual_num_approx(res, "RES_I2", 5.30, tol = 5e-2)
  expect_manual_num_approx(res, "RES_H2", 1.06, tol = 1e-2)
  expect_manual_num_approx(res, "RES_Q", 6.34, tol = 1e-2)
  expect_manual_num_approx(res, "RES_DFQ", 9, tol = 1e-12)
  expect_manual_num_approx(res, "RES_PQ", 0.7054, tol = 1e-3)
  expect_manual_num_approx(res, "RES_Z", 7.95, tol = 2e-2)
  expect_manual_num_approx(res, "RES_N", 10, tol = 1e-12)
})

test_that("meta set example 2: declaring effect sizes and confidence intervals", {
  res <- run_manual_example(
    c(
      'use "metaset.dta", clear',
      'display "SET95"',
      "meta set es cil ciu",
      'display "SUM95"',
      "meta summarize",
      'display "SET90"',
      "meta set es cil90 ciu90, civarlevel(90)",
      'display "SUM90"',
      "meta summarize",
      'display "THETA90=" r(theta)',
      'display "CI_LB90=" r(ci_lb)',
      'display "CI_UB90=" r(ci_ub)',
      'display "TAU290=" r(tau2)'
    ),
    data = "metaset"
  )

  expect_identical(res$status, 0L, info = res$output)

  s95 <- manual_section(res, "SET95", "SUM95")
  expect_manual_output_match(s95, "Std\\. err\\.:\\s+_meta_se")
  expect_manual_output_match(s95, "CI level:\\s+95%, controlled by level\\(\\)")
  expect_manual_output_match(s95, "User CI:\\s+\\[cil,\\s*ciu\\]")
  expect_manual_output_match(s95, "User CI level:\\s+95%, controlled by civarlevel\\(\\)")

  sum95 <- manual_section(res, "SUM95", "SET90")
  expect_manual_row_approx(sum95, "^\\s*theta\\s+", c(1.138, 0.857, 1.418), tol = 1e-3)
  expect_manual_output_match(sum95, "tau2\\s+=\\s+0\\.0157")

  s90 <- manual_section(res, "SET90", "SUM90")
  expect_manual_output_match(s90, "CI level:\\s+95%, controlled by level\\(\\)")
  expect_manual_output_match(s90, "User CI:\\s+\\[cil90,\\s*ciu90\\]")
  expect_manual_output_match(s90, "User CI level:\\s+90%, controlled by civarlevel\\(\\)")

  sum90 <- manual_section(res, "SUM90")
  expect_manual_row_approx(sum90, "^\\s*theta\\s+", c(1.138, 0.857, 1.418), tol = 1e-3)
  expect_manual_num_approx(res, "THETA90", 1.138, tol = 1e-3)
  expect_manual_num_approx(res, "CI_LB90", 0.857, tol = 1e-3)
  expect_manual_num_approx(res, "CI_UB90", 1.418, tol = 1e-3)
  expect_manual_num_approx(res, "TAU290", 0.0157, tol = 5e-4)
})

test_that("meta set example 3: models and methods including common-effect meta bias guard", {
  res <- run_manual_example(
    c(
      'use "metaset.dta", clear',
      'display "DL_SEC"',
      "meta set es se, random(dlaird)",
      'display "FIX_SEC"',
      "meta set es se, fixed",
      'display "COM_SEC"',
      "meta set es se, common",
      "capture noisily meta bias x, egger",
      'display "BIAS_RC=" _rc'
    ),
    data = "metaset"
  )

  expect_identical(res$status, 0L, info = res$output)

  dl <- manual_section(res, "DL_SEC", "FIX_SEC")
  expect_manual_output_match(dl, "Model:\\s+Random effects")
  expect_manual_output_match(dl, "Method:\\s+DerSimonian-Laird")

  fx <- manual_section(res, "FIX_SEC", "COM_SEC")
  expect_manual_output_match(fx, "Model:\\s+Fixed effects")
  expect_manual_output_match(fx, "Method:\\s+Inverse-variance")

  cm <- manual_section(res, "COM_SEC")
  expect_manual_output_match(cm, "Model:\\s+Common effect")
  expect_manual_output_match(cm, "Method:\\s+Inverse-variance")
  expect_manual_output_match(cm, "meta bias with moderators not supported with a common-effect model")
  expect_manual_num_approx(res, "BIAS_RC", 498, tol = 1e-12)
})

test_that("meta set examples 4-5: labels, level(90), nometashow, and studysize()", {
  res <- run_manual_example(
    c(
      'use "metaset.dta", clear',
      'display "SET_OPT"',
      'meta set es se, studylabel(studylab) eslabel("Mean diff.") level(90) nometashow',
      'display "SUM_OPT"',
      "meta summarize",
      'display "SET_SS"',
      "meta set es se, studysize(ssize)"
    ),
    data = "metaset"
  )

  expect_identical(res$status, 0L, info = res$output)

  so <- manual_section(res, "SET_OPT", "SUM_OPT")
  expect_manual_output_match(so, "Study label:\\s+studylab")
  expect_manual_output_match(so, "Label:\\s+Mean diff\\.")
  expect_manual_output_match(so, "CI level:\\s+90%")

  sumo <- manual_section(res, "SUM_OPT", "SET_SS")
  expect_false(any(grepl("Effect-size label:", sumo$lines)))
  expect_manual_output_match(sumo, "Mean diff\\.")
  expect_manual_output_match(sumo, "\\[90% conf\\. interval\\]")
  expect_manual_row_approx(sumo, "Smith et al\\. \\(1984\\)", c(1.480, -0.057, 3.016, 2.30), tol = 1e-2)
  expect_manual_row_approx(sumo, "Assaad et al\\. \\(2019\\)", c(1.805, 0.164, 3.446, 2.02), tol = 1e-2)
  expect_manual_row_approx(sumo, "^\\s*theta\\s+", c(1.138, 0.902, 1.373), tol = 1e-3)

  ss <- manual_section(res, "SET_SS")
  expect_manual_output_match(ss, "Study size:\\s+ssize")
})
