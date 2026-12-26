# Stata 19 Base Reference Manual — tnbreg
# https://www.stata.com/manuals/rtnbreg.pdf

test_that("tnbreg Ex 1: zero-truncated negative binomial with cluster VCE", {
  res <- run_manual_example(
    c(
      'use "medpar.dta"',
      "tnbreg los died hmo type2-type3, vce(cluster provnum) nolog"
    ),
    data = c("medpar")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,495")
  expect_manual_output_match(res, "Truncation\\s+point\\s+=\\s+0\\s+Wald\\s+chi2\\(4\\)\\s+=\\s+36\\.01")
  expect_manual_output_match(res, "Dispersion:\\s+mean\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+pseudolikelihood\\s+=\\s+-4737\\.535\\s+Pseudo\\s+R2\\s+=\\s+0\\.0139")
  expect_manual_output_match(res, "\\(Std\\.\\s+err\\.\\s+adjusted\\s+for\\s+54\\s+clusters\\s+in\\s+provnum\\)")
  expect_manual_output_match(res, "died\\s+-\\.2521884\\s+\\.061533\\s+-4\\.10\\s+0\\.000\\s+-\\.3727908\\s+-\\.1315859")
  expect_manual_output_match(res, "hmo\\s+-\\.0754173\\s+\\.0533132\\s+-1\\.41\\s+0\\.157\\s+-\\.1799091\\s+\\.0290746")
  expect_manual_output_match(res, "type2\\s+\\.2685095\\s+\\.0666474\\s+4\\.03\\s+0\\.000\\s+\\.137883\\s+\\.3991359")
  expect_manual_output_match(res, "type3\\s+\\.7668101\\s+\\.2183505\\s+3\\.51\\s+0\\.000\\s+\\.338851\\s+1\\.194769")
  # Approx (1e-6): last-digit MLE/CI rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.224028, 0.034727, 64.04, 0.000, 2.155964, 2.292091), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*/lnalpha\\s+", c(-0.630108, 0.0764019, -0.779853, -0.480363), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*alpha\\s+", c(0.5325343, 0.0406866, 0.4584734, 0.6185588), tol = 1e-6)
})

test_that("tnbreg Ex 2: varying truncation points ll(minstay) with cluster VCE", {
  res <- run_manual_example(
    c(
      'use "medproviders.dta"',
      "tnbreg los died hmo type2-type3, ll(minstay) vce(cluster hospital) nolog"
    ),
    data = c("medproviders")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+2,144")
  expect_manual_output_match(res, "Truncation\\s+points:\\s+minstay\\s+Wald\\s+chi2\\(4\\)\\s+=\\s+15\\.22")
  expect_manual_output_match(res, "Dispersion:\\s+mean\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0043")
  expect_manual_output_match(res, "Log\\s+pseudolikelihood\\s+=\\s+-7864\\.0928\\s+Pseudo\\s+R2\\s+=\\s+0\\.0007")
  expect_manual_output_match(res, "\\(Std\\.\\s+err\\.\\s+adjusted\\s+for\\s+100\\s+clusters\\s+in\\s+hospital\\)")
  # Approx (5e-6): last-digit MLE/CI rounding on varying truncation ll(minstay).
  expect_manual_row_approx(res, "^\\s*died\\s+", c(0.078104, 0.0303598, 2.57, 0.010, 0.0185998, 0.1376081), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*hmo\\s+", c(-0.0731132, 0.0368897, -1.98, 0.047, -0.1454158, -0.0008107), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*type2\\s+", c(0.0294132, 0.0390166, 0.75, 0.451, -0.047058, 0.1058845), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*type3\\s+", c(0.0626348, 0.0540123, 1.16, 0.246, -0.0432273, 0.168497), tol = 1e-6)
  # Note: coef & CI_hi are 3.0149630/3.0719770 vs PDF 3.014964/3.071978 (IEEE float boundary ~1e-6).
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(3.014964, 0.0290895, 103.64, 0.000, 2.95795, 3.071978), tol = c(2e-6, 1e-6, 0.02, 1e-4, 1e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*/lnalpha\\s+", c(-0.996512, 0.0828691, -1.158932, -0.8340916), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*alpha\\s+", c(0.3691649, 0.0305923, 0.313821, 0.4342688), tol = 2e-6)
})
