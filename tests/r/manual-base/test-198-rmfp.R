# Stata 19 Base Reference Manual — mfp
# https://www.stata.com/manuals/rmfp.pdf
#
# Example 1 (brcancer.dta):
#   Model II:
#     use "brcancer.dta", clear
#     stset rectime, fail(censrec)
#     mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr
#   Model III (p. 10 HR form and p. 11 nohr form):
#     use "brcancer.dta", clear
#     stset rectime, fail(censrec)
#     mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon
#     mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr
#
# Note: the zero()/catzero() snippets on p. 7 reference an unprovided smoking
# dataset (n_cigs/case/age) and are illustrative syntax only.

test_that("mfp: manual example 1 model II full iteration log, summary, coefficients, and stored e()", {
  res <- run_manual_example(
    c(
      'use "brcancer.dta", clear',
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr",
      'display "M2_N=" e(N)',
      'display "M2_LL=" e(ll)',
      'display "M2_CHI2=" e(chi2)',
      'display "M2_FP_NX=" e(fp_nx)',
      'display "M2_FP_DEV=" e(fp_dev)',
      'display "M2_FP_CMD=" e(fp_cmd)',
      'display "M2_FP_CMD2=" e(fp_cmd2)',
      'display "M2_FP_X1=" e(fp_x1)',
      'display "M2_FP_X5=" e(fp_x5)',
      'display "M2_FP_X6=" e(fp_x6)',
      'display "M2_FP_X9=" e(fp_x9)',
      'display "M2_FP_K1=" e(fp_k1)',
      'display "M2_FP_K2=" e(fp_k2)',
      'display "M2_FP_K4=" e(fp_k4)',
      'display "M2_FP_K5=" e(fp_k5)',
      'display "M2_FP_K6=" e(fp_k6)',
      'display "M2_FP_K9=" e(fp_k9)',
      'display "M2_ID1=" e(Fp_id1)',
      'display "M2_ID2=" e(Fp_id2)',
      'display "M2_FD1=" e(Fp_fd1)',
      'display "M2_FD2=" e(Fp_fd2)',
      'display "M2_FD4=" e(Fp_fd4)',
      'display "M2_FD5=" e(Fp_fd5)',
      'display "M2_FD6=" e(Fp_fd6)',
      'display "M2_FD9=" e(Fp_fd9)',
      'display "M2_AL1=" e(Fp_al1)',
      'display "M2_SE1=" e(Fp_se1)',
      'display "M2_SE9=" e(Fp_se9)',
      'display "M2_RT_ROWS=" rowsof(r(table))',
      'display "M2_RT_COLS=" colsof(r(table))'
    ),
    data = "brcancer"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Initial untransformed deviance and iteration header.
  expect_manual_output_match(res, "Deviance for model with all terms untransformed\\s*=\\s*3471\\.637,\\s*686 observations")
  expect_manual_output_match(res, "Variable\\s+Model\\s+\\(vs\\.\\)\\s+Deviance\\s+Dev diff\\.\\s+P\\s+Powers\\s+\\(vs\\.\\)")

  # Cycle 1 iteration rows (manual p. 8).
  expect_manual_output_match(res, "x5\\s+null\\s+FP2\\s+3503\\.610\\s+61\\.366\\s+0\\.000\\*\\s+\\.\\s+\\.5\\s+3")
  expect_manual_output_match(res, "Lin\\.\\s+3471\\.637\\s+29\\.393\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3449\\.203\\s+6\\.959\\s+0\\.031\\+\\s+0")
  expect_manual_output_match(res, "Final\\s+3442\\.244\\s+\\.5\\s+3")
  expect_manual_output_match(res, "x6\\s+null\\s+FP2\\s+3464\\.113\\s+29\\.917\\s+0\\.000\\*\\s+\\.\\s+-2\\s+\\.5")
  expect_manual_output_match(res, "Lin\\.\\s+3442\\.244\\s+8\\.048\\s+0\\.045\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3435\\.550\\s+1\\.354\\s+0\\.508\\s+\\.5")
  expect_manual_output_match(res, "Final\\s+3435\\.550\\s+\\.5")
  expect_manual_output_match(res, "\\[hormon included with 1 df in model\\]")
  expect_manual_output_match(res, "x4a\\s+null\\s+Lin\\.\\s+3440\\.749\\s+5\\.199\\s+0\\.023\\*\\s+\\.\\s+1")
  expect_manual_output_match(res, "x3\\s+null\\s+FP2\\s+3436\\.832\\s+3\\.560\\s+0\\.469\\s+\\.\\s+-2\\s+3")
  expect_manual_output_match(res, "x2\\s+null\\s+Lin\\.\\s+3437\\.589\\s+0\\.756\\s+0\\.384\\s+\\.\\s+1")
  expect_manual_output_match(res, "x4b\\s+null\\s+Lin\\.\\s+3437\\.848\\s+0\\.259\\s+0\\.611\\s+\\.\\s+1")
  expect_manual_output_match(res, "x1\\s+null\\s+FP2\\s+3437\\.893\\s+18\\.085\\s+0\\.001\\*\\s+\\.\\s+-2\\s+-\\.5")
  expect_manual_output_match(res, "Lin\\.\\s+3437\\.848\\s+18\\.040\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3433\\.628\\s+13\\.820\\s+0\\.001\\+\\s+-2")
  expect_manual_output_match(res, "Final\\s+3419\\.808\\s+-2\\s+-\\.5")
  expect_manual_output_match(res, "x7\\s+null\\s+FP2\\s+3420\\.805\\s+3\\.715\\s+0\\.446\\s+\\.\\s+-\\.5\\s+3")
  expect_manual_output_match(res, "End of Cycle 1: Deviance\\s*=\\s+3420\\.805")

  # Cycle 2 iteration rows (manual p. 8).
  expect_manual_output_match(res, "x5\\s+null\\s+FP2\\s+3494\\.867\\s+74\\.143\\s+0\\.000\\*\\s+\\.\\s+-2\\s+-1")
  expect_manual_output_match(res, "Lin\\.\\s+3451\\.795\\s+31\\.071\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3428\\.023\\s+7\\.299\\s+0\\.026\\+\\s+0")
  expect_manual_output_match(res, "Final\\s+3420\\.724\\s+-2\\s+-1")
  expect_manual_output_match(res, "x6\\s+null\\s+FP2\\s+3452\\.093\\s+32\\.704\\s+0\\.000\\*\\s+\\.\\s+0\\s+0")
  expect_manual_output_match(res, "Lin\\.\\s+3427\\.703\\s+8\\.313\\s+0\\.040\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3420\\.724\\s+1\\.334\\s+0\\.513\\s+\\.5")
  expect_manual_output_match(res, "x4a\\s+null\\s+Lin\\.\\s+3425\\.310\\s+4\\.586\\s+0\\.032\\*\\s+\\.\\s+1")
  expect_manual_output_match(res, "x3\\s+null\\s+FP2\\s+3420\\.724\\s+5\\.305\\s+0\\.257\\s+\\.\\s+-\\.5\\s+0")
  expect_manual_output_match(res, "x2\\s+null\\s+Lin\\.\\s+3420\\.724\\s+0\\.214\\s+0\\.644\\s+\\.\\s+1")
  expect_manual_output_match(res, "x4b\\s+null\\s+Lin\\.\\s+3420\\.724\\s+0\\.145\\s+0\\.703\\s+\\.\\s+1")
  expect_manual_output_match(res, "x1\\s+null\\s+FP2\\s+3440\\.057\\s+19\\.333\\s+0\\.001\\*\\s+\\.\\s+-2\\s+-\\.5")
  expect_manual_output_match(res, "Lin\\.\\s+3440\\.038\\s+19\\.314\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3436\\.949\\s+16\\.225\\s+0\\.000\\+\\s+-2")
  expect_manual_output_match(res, "x7\\s+null\\s+FP2\\s+3420\\.724\\s+2\\.152\\s+0\\.708\\s+\\.\\s+-1\\s+3")

  # Exact convergence cycle count from Stata 19 manual (p. 9).
  expect_manual_output_match(res, "Fractional polynomial fitting algorithm converged after 2 cycles\\.")

  # Transformations of covariates (manual p. 9).
  expect_manual_output_match(res, "Transformations of covariates:")
  expect_manual_output_match(res, "-> gen double Ix1__1 = X\\^-2-\\.0355294635 if e\\(sample\\)")
  expect_manual_output_match(res, "-> gen double Ix1__2 = X\\^-\\.5-\\.4341573547 if e\\(sample\\)")
  expect_manual_output_match(res, "\\(where: X = x1/10\\)")
  expect_manual_output_match(res, "-> gen double Ix5__1 = X\\^-2-3\\.983723313 if e\\(sample\\)")
  expect_manual_output_match(res, "-> gen double Ix5__2 = X\\^-1-1\\.99592668 if e\\(sample\\)")
  expect_manual_output_match(res, "\\(where: X = x5/10\\)")
  expect_manual_output_match(res, "-> gen double Ix6__1 = X\\^\\.5-\\.3331600619 if e\\(sample\\)")
  expect_manual_output_match(res, "\\(where: X = \\(x6\\+1\\)/1000\\)")

  # Final summary table (manual p. 9).
  expect_manual_output_match(res, "Final multivariable fractional polynomial model for _t")
  expect_manual_output_match(res, "^\\s*x1\\s+4\\s+0\\.0500\\s+0\\.0500\\s+in\\s+4\\s+-2\\s+-\\.5")
  expect_manual_output_match(res, "^\\s*x2\\s+1\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x3\\s+4\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x4a\\s+1\\s+0\\.0500\\s+0\\.0500\\s+in\\s+1\\s+1")
  expect_manual_output_match(res, "^\\s*x4b\\s+1\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x5\\s+4\\s+0\\.0500\\s+0\\.0500\\s+in\\s+4\\s+-2\\s+-1")
  expect_manual_output_match(res, "^\\s*x6\\s+4\\s+0\\.0500\\s+0\\.0500\\s+in\\s+2\\s+\\.5")
  expect_manual_output_match(res, "^\\s*x7\\s+4\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*hormon\\s+1\\s+1\\.0000\\s+0\\.0500\\s+in\\s+1\\s+1")

  # Cox regression header & all 7 rows (manual p. 9).
  expect_manual_output_match(res, "Cox regression -- Breslow method for ties")
  expect_manual_output_match(res, "Entry time _t0\\s+Number of obs\\s*=\\s+686")
  expect_manual_output_match(res, "LR chi2\\(7\\)\\s*=\\s+155\\.62")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s+-1710\\.3619\\s+Pseudo R2\\s*=\\s+0\\.0435")
  expect_manual_row_approx(res, "^\\s*Ix1__1\\b", c(44.73377, 8.256682, 5.42, 0.000, 28.55097, 60.91657), tol = 5e-4, label = "Model II Ix1__1")
  expect_manual_row_approx(res, "^\\s*Ix1__2\\b", c(-17.92302, 3.909611, -4.58, 0.000, -25.58571, -10.26032), tol = 5e-4, label = "Model II Ix1__2")
  expect_manual_row_approx(res, "^\\s*x4a\\b", c(0.5006982, 0.2496324, 2.01, 0.045, 0.0114276, 0.9899687), tol = 5e-4, label = "Model II x4a")
  expect_manual_row_approx(res, "^\\s*Ix5__1\\b", c(0.0387904, 0.0076972, 5.04, 0.000, 0.0237041, 0.0538767), tol = 5e-5, label = "Model II Ix5__1")
  expect_manual_row_approx(res, "^\\s*Ix5__2\\b", c(-0.5490645, 0.0864255, -6.35, 0.000, -0.7184554, -0.3796736), tol = 5e-4, label = "Model II Ix5__2")
  expect_manual_row_approx(res, "^\\s*Ix6__1\\b", c(-1.806966, 0.3506314, -5.15, 0.000, -2.494191, -1.119741), tol = 5e-4, label = "Model II Ix6__1")
  expect_manual_row_approx(res, "^\\s*hormon\\b", c(-0.4024169, 0.1280843, -3.14, 0.002, -0.6534575, -0.1513763), tol = 5e-4, label = "Model II hormon")
  expect_manual_output_match(res, "Deviance = 3420\\.724\\.")

  # Stored e() and r(table) results (manual p. 12).
  expect_equal(manual_num(res, "M2_N"), 686)
  expect_equal(manual_num(res, "M2_LL"), -1710.3619, tolerance = 5e-5)
  expect_equal(manual_num(res, "M2_CHI2"), 155.62, tolerance = 5e-3)
  expect_equal(manual_num(res, "M2_FP_NX"), 9)
  expect_equal(manual_num(res, "M2_FP_DEV"), 3420.724, tolerance = 5e-4)
  expect_identical(manual_tag(res, "M2_FP_CMD"), "fracpoly")
  expect_identical(manual_tag(res, "M2_FP_CMD2"), "mfp")
  expect_identical(manual_tag(res, "M2_FP_X1"), "x1")
  expect_identical(manual_tag(res, "M2_FP_X5"), "x5")
  expect_identical(manual_tag(res, "M2_FP_X6"), "x6")
  expect_identical(manual_tag(res, "M2_FP_X9"), "hormon")
  expect_identical(manual_tag(res, "M2_FP_K1"), "-2 -.5")
  expect_identical(manual_tag(res, "M2_FP_K2"), ".")
  expect_identical(manual_tag(res, "M2_FP_K4"), "1")
  expect_identical(manual_tag(res, "M2_FP_K5"), "-2 -1")
  expect_identical(manual_tag(res, "M2_FP_K6"), ".5")
  expect_identical(manual_tag(res, "M2_FP_K9"), "1")
  expect_equal(manual_num(res, "M2_ID1"), 4)
  expect_equal(manual_num(res, "M2_ID2"), 1)
  expect_equal(manual_num(res, "M2_FD1"), 4)
  expect_equal(manual_num(res, "M2_FD2"), 0)
  expect_equal(manual_num(res, "M2_FD4"), 1)
  expect_equal(manual_num(res, "M2_FD5"), 4)
  expect_equal(manual_num(res, "M2_FD6"), 2)
  expect_equal(manual_num(res, "M2_FD9"), 1)
  expect_equal(manual_num(res, "M2_AL1"), 0.05)
  expect_equal(manual_num(res, "M2_SE1"), 0.05)
  expect_equal(manual_num(res, "M2_SE9"), 1)
  expect_equal(manual_num(res, "M2_RT_ROWS"), 9)
  expect_equal(manual_num(res, "M2_RT_COLS"), 7)
})

test_that("mfp: manual example 1 model III (x5e) with nohr and default HR form", {
  res <- run_manual_example(
    c(
      'use "brcancer.dta", clear',
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr",
      'display "M3_N=" e(N)',
      'display "M3_LL=" e(ll)',
      'display "M3_CHI2=" e(chi2)',
      'display "M3_FP_NX=" e(fp_nx)',
      'display "M3_FP_DEV=" e(fp_dev)',
      'display "M3_FP_X6=" e(fp_x6)',
      'display "M3_FP_K6=" e(fp_k6)',
      'display "M3_ID6=" e(Fp_id6)',
      'display "M3_FD6=" e(Fp_fd6)',
      'use "brcancer.dta", clear',
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon",
      'display "M3HR_DEV=" e(fp_dev)',
      'display "M3HR_LL=" e(ll)',
      'display "M3HR_CHI2=" e(chi2)'
    ),
    data = "brcancer"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Final summary table (manual p. 11).
  expect_manual_output_match(res, "Final multivariable fractional polynomial model for _t")
  expect_manual_output_match(res, "^\\s*x1\\s+4\\s+0\\.0500\\s+0\\.0500\\s+in\\s+4\\s+-2\\s+-\\.5")
  expect_manual_output_match(res, "^\\s*x2\\s+1\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x3\\s+4\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x4a\\s+1\\s+0\\.0500\\s+0\\.0500\\s+in\\s+1\\s+1")
  expect_manual_output_match(res, "^\\s*x4b\\s+1\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*x5e\\s+2\\s+0\\.0500\\s+0\\.0500\\s+in\\s+1\\s+1")
  expect_manual_output_match(res, "^\\s*x6\\s+4\\s+0\\.0500\\s+0\\.0500\\s+in\\s+2\\s+\\.5")
  expect_manual_output_match(res, "^\\s*x7\\s+4\\s+0\\.0500\\s+0\\.0500\\s+out\\s+0")
  expect_manual_output_match(res, "^\\s*hormon\\s+1\\s+1\\.0000\\s+0\\.0500\\s+in\\s+1\\s+1")

  # Cox regression header & all 6 rows (manual p. 11).
  expect_manual_output_match(res, "Cox regression -- Breslow method for ties")
  expect_manual_output_match(res, "Entry time _t0\\s+Number of obs\\s*=\\s+686")
  expect_manual_output_match(res, "LR chi2\\(6\\)\\s*=\\s+153\\.11")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s+-1711\\.6186\\s+Pseudo R2\\s*=\\s+0\\.0428")
  expect_manual_row_approx(res, "^\\s*Ix1__1\\b", c(43.55382, 8.253433, 5.28, 0.000, 27.37738, 59.73025), tol = 5e-4, label = "Model III Ix1__1")
  expect_manual_row_approx(res, "^\\s*Ix1__2\\b", c(-17.48136, 3.911882, -4.47, 0.000, -25.14851, -9.814212), tol = 5e-4, label = "Model III Ix1__2")
  expect_manual_row_approx(res, "^\\s*x4a\\b", c(0.5174351, 0.2493739, 2.07, 0.038, 0.0286713, 1.006199), tol = 5e-4, label = "Model III x4a")
  expect_manual_row_approx(res, "^\\s*Ix5e__1\\b", c(-1.981213, 0.2268903, -8.73, 0.000, -2.425909, -1.536516), tol = 5e-4, label = "Model III Ix5e__1")
  expect_manual_row_approx(res, "^\\s*Ix6__1\\b", c(-1.84008, 0.3508432, -5.24, 0.000, -2.52772, -1.15244), tol = 5e-4, label = "Model III Ix6__1")
  expect_manual_row_approx(res, "^\\s*hormon\\b", c(-0.3944998, 0.128097, -3.08, 0.002, -0.6455654, -0.1434342), tol = 5e-4, label = "Model III hormon")
  expect_manual_output_match(res, "Deviance = 3423\\.237\\.")

  # Stored e() results.
  expect_equal(manual_num(res, "M3_N"), 686)
  expect_equal(manual_num(res, "M3_LL"), -1711.6186, tolerance = 5e-5)
  expect_equal(manual_num(res, "M3_CHI2"), 153.11, tolerance = 5e-3)
  expect_equal(manual_num(res, "M3_FP_NX"), 9)
  expect_equal(manual_num(res, "M3_FP_DEV"), 3423.237, tolerance = 5e-4)
  expect_identical(manual_tag(res, "M3_FP_X6"), "x5e")
  expect_identical(manual_tag(res, "M3_FP_K6"), "1")
  expect_equal(manual_num(res, "M3_ID6"), 2)
  expect_equal(manual_num(res, "M3_FD6"), 1)

  # Default hazard-ratio form (manual p. 10).
  expect_equal(manual_num(res, "M3HR_DEV"), 3423.237, tolerance = 5e-4)
  expect_equal(manual_num(res, "M3HR_LL"), -1711.6186, tolerance = 5e-5)
  expect_equal(manual_num(res, "M3HR_CHI2"), 153.11, tolerance = 5e-3)
})
