# Stata 19 Base Reference Manual — rocregpostestimation
# https://www.stata.com/manuals/rrocregpostestimation.pdf
#
# Examples covered (55/55 manual commands):
#   Example 1: Parametric ROC, AUC on nnhs (predict auc, normal/percentile/BC CIs)
#   Example 2: Parametric ROC, invROC, and ROC value on dp (bootstrap bfile)
#   Example 3: Maximum likelihood ROC, invROC, and ROC value on dp
#   Example 4: Maximum likelihood ROC, pAUC, and ROC value on ct2 (classvar())
#   Example 5: Nonparametric ROC, invROC, and pAUC on wiedat2b (estat nproc + r()/e())
#
# Known Dodo gaps documented by honest failing assertions below:
#   - Ex 1: predict ..., ci(stub) creates stubl/stubu instead of Stata's stub_l/stub_u.
#   - Ex 2: rocreg probit ... ctrlmodel(strata) on dp fails to converge.
#   - Ex 3: rocreg probit ... ml cluster(id) on dp fails to converge.
#   - Ex 4: rocreg status mod1 mod2 mod3, probit ml fits only mod1 with bootstrap;
#     predict ..., classvar(mod1) fails ("option classvar(mod1) not implemented after rocreg").
#   - Ex 5: rocreg d y1, invroc(.6) bootcc ignores invroc(.6) and reports AUC;
#     estat nproc is not implemented.

# Return lines starting at the first header matching `header_pattern`, ending
# before the next matching `stop_pattern` (if supplied).
lines_block <- function(res, header_pattern, stop_pattern = NULL) {
  idx <- grep(header_pattern, res$lines, perl = TRUE)
  if (length(idx) == 0L) {
    return(list(lines = character(), output = res$output))
  }
  s <- idx[1L]
  e <- length(res$lines)
  if (!is.null(stop_pattern)) {
    stops <- grep(stop_pattern, res$lines[(s + 1L):e], perl = TRUE)
    if (length(stops) > 0L) e <- s + stops[1L] - 1L
  }
  list(lines = res$lines[s:e], output = paste(res$lines[s:e], collapse = "\n"))
}

test_that("rocregpostestimation Ex 1: nnhs parametric AUC predict with N/P/BC CIs", {
  res <- run_manual_example(
    c(
      'use "nnhs.dta", clear',
      "rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1)",
      "set obs 5061",
      "quietly replace currage = 30 in 5059",
      "quietly replace currage = 40 in 5060",
      "quietly replace currage = 50 in 5061",
      "predict predAUC in 5059/5061, auc se(seAUC) ci(cin) bfile(nnhs2y1)",
      "list currage predAUC seAUC cin* in 5059/5061",
      "drop *AUC*",
      "predict predAUC in 5059/5061, auc se(seAUC) ci(cip) bfile(nnhs2y1) btype(p)",
      "list currage predAUC cip* in 5059/5061",
      "drop *AUC*",
      "predict predAUC in 5059/5061, auc se(seAUC) ci(cibc) bfile(nnhs2y1) btype(bc)",
      "list currage predAUC cibc* in 5059/5061"
    ),
    data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual variable naming convention: ci(stub) creates stub_l and stub_u
  expect_manual_output_match(res, "\\bcin_l\\b.*\\bcin_u\\b")
  expect_manual_output_match(res, "\\bcip_l\\b.*\\bcip_u\\b")
  expect_manual_output_match(res, "\\bcibc_l\\b.*\\bcibc_u\\b")

  # Strict point AUC checks (manual pp. 5-6)
  expect_manual_row_approx(res, "^\\s*5059\\.\\s+30\\s+", c(0.5209999), tol = 1e-5, label = "AUC 5059 exact")
  expect_manual_row_approx(res, "^\\s*5060\\.\\s+40\\s+", c(0.6479176), tol = 1e-5, label = "AUC 5060 exact")
  expect_manual_row_approx(res, "^\\s*5061\\.\\s+50\\s+", c(0.7601378), tol = 1e-5, label = "AUC 5061 exact")

  # Normal CI block (sliced by list header so rows cannot cross-match)
  blk_n <- lines_block(res, "currage\\s+predAUC\\s+seAUC\\s+cin", "currage\\s+predAUC\\s+cip")
  expect_manual_row_approx(blk_n, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.076013, 0.3720171, 0.6699827), tol = 0.02, label = "cin 5059")
  expect_manual_row_approx(blk_n, "^\\s*5060\\.\\s+40\\s+", c(0.6479176, 0.0284218, 0.592212, 0.7036232), tol = 0.02, label = "cin 5060")
  expect_manual_row_approx(blk_n, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.0794346, 0.6044489, 0.9158267), tol = 0.02, label = "cin 5061")

  # Percentile CI block
  blk_p <- lines_block(res, "currage\\s+predAUC\\s+cip", "currage\\s+predAUC\\s+cibc")
  expect_manual_row_approx(blk_p, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.3625608, 0.6615624), tol = 0.02, label = "cip 5059")
  expect_manual_row_approx(blk_p, "^\\s*5060\\.\\s+40\\s+", c(0.6479176, 0.5874361, 0.702619), tol = 0.02, label = "cip 5060")
  expect_manual_row_approx(blk_p, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.5836248, 0.8910214), tol = 0.02, label = "cip 5061")

  # Bias-corrected CI block
  blk_bc <- lines_block(res, "currage\\s+predAUC\\s+cibc")
  expect_manual_row_approx(blk_bc, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.3733315, 0.6669934), tol = 0.02, label = "cibc 5059")
  expect_manual_row_approx(blk_bc, "^\\s*5060\\.\\s+40\\s+", c(0.6479176, 0.5901812, 0.7038136), tol = 0.02, label = "cibc 5060")
  expect_manual_row_approx(blk_bc, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.5738162, 0.8882028), tol = 0.02, label = "cibc 5061")
})

test_that("rocregpostestimation Ex 2: dp bootstrap predict roc and invroc", {
  res <- run_manual_example(
    c(
      "clear",
      "input xf xl xd rocinp invrocinp",
      "10.01 5.5 .5 .2 .",
      "10.01 6.5 4 .2 .",
      "10.01 5.5 .5 .7 .5",
      "10.01 6.5 4 .7 .5",
      "end",
      "save newdata",
      'use "dp.dta", clear',
      "quietly rocreg d nsnr, ctrlcov(xf xl) roccov(xf xl xd) probit cluster(id) nobstrata ctrlfprall bseed(156385) breps(50) ctrlmodel(strata) bsave(nsnrf)",
      "append using newdata",
      "list xf xl xd invrocinp rocinp in 1849/1852",
      "predict rocit in 1849/1852, roc at(rocinp) se(seroc) ci(cin) bfile(nsnrf)",
      "list xf xl xd rocinp rocit seroc if !missing(rocit)",
      "list xf xl xd rocinp rocit cin* if inlist(_n, 1849, 1851)",
      "list xf xl xd rocinp rocit cin* if inlist(_n, 1850, 1852)",
      "drop ci*",
      "predict invrocit in 1849/1852, invroc at(invrocinp) se(serocinv) ci(cin) bfile(nsnrf)",
      "list xf xl xd invrocinp invrocit serocinv if !missing(invrocit)",
      "list xf xl xd invrocinp invrocit cin* in 1851",
      "list xf xl xd invrocinp invrocit cin* in 1852"
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bcin_l\\b.*\\bcin_u\\b")

  # Strict point estimates (manual pp. 7-8)
  expect_manual_row_approx(res, "^\\s*1849\\.\\s+", c(10.01, 5.5, 0.5, 0.2, 0.7652956), tol = 1e-4, label = "boot rocit 1849 pt")
  expect_manual_row_approx(res, "^\\s*1850\\.\\s+", c(10.01, 6.5, 4, 0.2, 0.9672505), tol = 1e-4, label = "boot rocit 1850 pt")
  expect_manual_row_approx(res, "^\\s*1851\\.\\s+", c(10.01, 5.5, 0.5, 0.7, 0.9835816), tol = 1e-4, label = "boot rocit 1851 pt")
  expect_manual_row_approx(res, "^\\s*1852\\.\\s+", c(10.01, 6.5, 4, 0.7, 0.999428), tol = 1e-4, label = "boot rocit 1852 pt")

  # Bootstrap SEs and CIs (breps=50, RNG stream tolerance)
  blk_rse <- lines_block(res, "rocinp\\s+rocit\\s+seroc", "rocinp\\s+rocit\\s+cin")
  expect_manual_row_approx(blk_rse, "^\\s*1849\\.\\s+", c(10.01, 5.5, 0.5, 0.2, 0.7652956, 0.0624187), tol = 0.03, label = "boot seroc 1849")
  expect_manual_row_approx(blk_rse, "^\\s*1850\\.\\s+", c(10.01, 6.5, 4, 0.2, 0.9672505, 0.0162785), tol = 0.03, label = "boot seroc 1850")
  expect_manual_row_approx(blk_rse, "^\\s*1851\\.\\s+", c(10.01, 5.5, 0.5, 0.7, 0.9835816, 0.0133583), tol = 0.03, label = "boot seroc 1851")
  expect_manual_row_approx(blk_rse, "^\\s*1852\\.\\s+", c(10.01, 6.5, 4, 0.7, 0.999428, 0.0007784), tol = 0.03, label = "boot seroc 1852")

  blk_rci <- lines_block(res, "rocinp\\s+rocit\\s+cin", "invrocit\\s+serocinv")
  expect_manual_row_approx(blk_rci, "^\\s*1849\\.\\s+", c(10.01, 5.5, 0.5, 0.2, 0.7652956, 0.6429572, 0.887634), tol = 0.03, label = "boot roc ci 1849")
  expect_manual_row_approx(blk_rci, "^\\s*1851\\.\\s+", c(10.01, 5.5, 0.5, 0.7, 0.9835816, 0.9573998, 1.009763), tol = 0.03, label = "boot roc ci 1851")
  expect_manual_row_approx(blk_rci, "^\\s*1850\\.\\s+", c(10.01, 6.5, 4, 0.2, 0.9672505, 0.9353452, 0.9991558), tol = 0.03, label = "boot roc ci 1850")
  expect_manual_row_approx(blk_rci, "^\\s*1852\\.\\s+", c(10.01, 6.5, 4, 0.7, 0.999428, 0.9979024, 1.000954), tol = 0.03, label = "boot roc ci 1852")

  blk_ise <- lines_block(res, "invrocit\\s+serocinv", "invrocit\\s+cin")
  expect_manual_row_approx(blk_ise, "^\\s*1851\\.\\s+", c(10.01, 5.5, 0.5, 0.5, 0.0615144, 0.0209516), tol = 0.03, label = "boot invrocit 1851")
  expect_manual_row_approx(blk_ise, "^\\s*1852\\.\\s+", c(10.01, 6.5, 4, 0.5, 0.0043298, 0.003835), tol = 0.03, label = "boot invrocit 1852")

  blk_ici <- lines_block(res, "invrocit\\s+cin")
  expect_manual_row_approx(blk_ici, "^\\s*1851\\.\\s+", c(10.01, 5.5, 0.5, 0.5, 0.0615144, 0.0204499, 0.1025789), tol = 0.03, label = "boot invroc ci 1851")
  expect_manual_row_approx(blk_ici, "^\\s*1852\\.\\s+", c(10.01, 6.5, 4, 0.5, 0.0043298, -0.0031867, 0.0118463), tol = 0.03, label = "boot invroc ci 1852")
})

test_that("rocregpostestimation Ex 3: dp ML predict roc and invroc", {
  res <- run_manual_example(
    c(
      "clear",
      "input xf xl xd rocinp invrocinp",
      "10.01 5.5 .5 .2 .",
      "10.01 6.5 4 .2 .",
      "10.01 5.5 .5 .7 .5",
      "10.01 6.5 4 .7 .5",
      "end",
      "save newdata",
      'use "dp.dta", clear',
      "rocreg d nsnr, probit ctrlcov(xf xl) roccov(xf xl xd) ml cluster(id)",
      "append using newdata",
      "list xf xl xd invrocinp rocinp in 1849/1852",
      "predict rocit in 1849/1852, roc at(rocinp) se(seroc) ci(ci)",
      "list xf xl xd rocinp rocit seroc ci_l ci_u if !missing(rocit), noobs",
      "drop ci*",
      "predict invrocit in 1851/1852, invroc at(invrocinp) se(serocinv) ci(ci)",
      "list xf xl xd invrocinp invrocit serocinv ci_l ci_u if !missing(invrocit), noobs"
    ),
    data = c("dp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bci_l\\b.*\\bci_u\\b")

  # Strict ML Wald results (manual p. 9)
  blk_roc <- lines_block(res, "rocinp\\s+rocit\\s+seroc\\s+ci_l", "invrocit\\s+serocinv\\s+ci_l")
  expect_manual_row_approx(blk_roc, "^\\s*10\\.01\\s+5\\.5\\s+\\.5\\s+\\.2\\s+", c(0.7608593, 0.0510501, 0.660803, 0.8609157), tol = 1e-4, label = "ML roc 1849")
  expect_manual_row_approx(blk_roc, "^\\s*10\\.01\\s+6\\.5\\s+4\\s+\\.2\\s+", c(0.9499408, 0.0179824, 0.914696, 0.9851856), tol = 1e-4, label = "ML roc 1850")
  expect_manual_row_approx(blk_roc, "^\\s*10\\.01\\s+5\\.5\\s+\\.5\\s+\\.7\\s+", c(0.978951, 0.0097382, 0.9598644, 0.9980376), tol = 1e-4, label = "ML roc 1851")
  expect_manual_row_approx(blk_roc, "^\\s*10\\.01\\s+6\\.5\\s+4\\s+\\.7\\s+", c(0.9985001, 0.0009657, 0.9966073, 1.000393), tol = 1e-4, label = "ML roc 1852")

  blk_inv <- lines_block(res, "invrocit\\s+serocinv\\s+ci_l")
  expect_manual_row_approx(blk_inv, "^\\s*10\\.01\\s+5\\.5\\s+\\.5\\s+\\.5\\s+", c(0.0578036, 0.0198626, 0.0188736, 0.0967336), tol = 1e-4, label = "ML invroc 1851")
  expect_manual_row_approx(blk_inv, "^\\s*10\\.01\\s+6\\.5\\s+4\\s+\\.5\\s+", c(0.0055624, 0.0032645, -0.0008359, 0.0119607), tol = 1e-4, label = "ML invroc 1852")
})

test_that("rocregpostestimation Ex 4: ct2 ML predict roc, invroc, pauc with classvar()", {
  res <- run_manual_example(
    c(
      'use "ct2.dta", clear',
      "rocreg status mod1 mod2 mod3, probit ml",
      "quietly generate paucinp = .3 in 111",
      "quietly replace paucinp = .8 in 112",
      "quietly generate invrocinp = .8 in 112",
      "quietly generate rocinp = .15 in 111",
      "quietly replace rocinp = .75 in 112",
      "predict roc1 in 111/112, classvar(mod1) roc at(rocinp) se(sr1) ci(cir1)",
      "list rocinp roc1 sr1 cir1* in 111/112",
      "predict roc3 in 111/112, classvar(mod3) roc at(roci) se(sr3) ci(cir3)",
      "list rocinp roc3 sr3 cir3* in 111/112",
      "predict invroc1 in 112, classvar(mod1) invroc at(invrocinp) se(sir1) ci(ciir1)",
      "list invrocinp invroc1 sir1 ciir1* in 112",
      "predict invroc3 in 112, classvar(mod3) invroc at(invrocinp) se(sir3) ci(ciir3)",
      "list invrocinp invroc3 sir3 ciir3* in 112",
      "predict pauc1 in 111/112, classvar(mod1) pauc at(paucinp) se(sp1) ci(cip1)",
      "list paucinp pauc1 sp1 cip1* in 111/112",
      "predict pauc3 in 111/112, classvar(mod3) pauc at(paucinp) se(sp3) ci(cip3)",
      "list paucinp pauc3 sp3 cip3* in 111/112"
    ),
    data = c("ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  for (stub in c("cir1", "cir3", "ciir1", "ciir3", "cip1", "cip3")) {
    expect_manual_output_match(res, sprintf("\\b%s_l\\b.*\\b%s_u\\b", stub, stub))
  }

  # Strict ML Wald results (manual pp. 10-11)
  blk_r1 <- lines_block(res, "rocinp\\s+roc1\\s+sr1", "rocinp\\s+roc3\\s+sr3")
  expect_manual_row_approx(blk_r1, "^\\s*111\\.\\s+\\.15\\s+", c(0.7934935, 0.0801363, 0.6364293, 0.9505578), tol = 1e-4, label = "roc1 111")
  expect_manual_row_approx(blk_r1, "^\\s*112\\.\\s+\\.75\\s+", c(0.9931655, 0.0069689, 0.9795067, 1.006824), tol = 1e-4, label = "roc1 112")

  blk_r3 <- lines_block(res, "rocinp\\s+roc3\\s+sr3", "invroc1\\s+sir1")
  expect_manual_row_approx(blk_r3, "^\\s*111\\.\\s+\\.15\\s+", c(0.8888596, 0.0520118, 0.7869184, 0.9908009), tol = 1e-4, label = "roc3 111")
  expect_manual_row_approx(blk_r3, "^\\s*112\\.\\s+\\.75\\s+", c(0.9953942, 0.0043435, 0.9868811, 1.003907), tol = 1e-4, label = "roc3 112")

  blk_i1 <- lines_block(res, "invroc1\\s+sir1", "invroc3\\s+sir3")
  expect_manual_row_approx(blk_i1, "^\\s*112\\.\\s+\\.8\\s+", c(0.1556435, 0.069699, 0.0190361, 0.292251), tol = 1e-4, label = "invroc1 112")

  blk_i3 <- lines_block(res, "invroc3\\s+sir3", "paucinp\\s+pauc1")
  expect_manual_row_approx(blk_i3, "^\\s*112\\.\\s+\\.8\\s+", c(0.0661719, 0.045316, -0.0226458, 0.1549896), tol = 1e-4, label = "invroc3 112")

  blk_p1 <- lines_block(res, "paucinp\\s+pauc1\\s+sp1", "paucinp\\s+pauc3\\s+sp3")
  expect_manual_row_approx(blk_p1, "^\\s*111\\.\\s+\\.3\\s+", c(0.221409, 0.0240351, 0.174301, 0.268517), tol = 1e-4, label = "pauc1 111")
  expect_manual_row_approx(blk_p1, "^\\s*112\\.\\s+\\.8\\s+", c(0.7033338, 0.0334766, 0.6377209, 0.7689466), tol = 1e-4, label = "pauc1 112")

  blk_p3 <- lines_block(res, "paucinp\\s+pauc3\\s+sp3")
  expect_manual_row_approx(blk_p3, "^\\s*111\\.\\s+\\.3\\s+", c(0.2540215, 0.0173474, 0.2200213, 0.2880217), tol = 1e-4, label = "pauc3 111")
  expect_manual_row_approx(blk_p3, "^\\s*112\\.\\s+\\.8\\s+", c(0.7420408, 0.0225192, 0.6979041, 0.7861776), tol = 1e-4, label = "pauc3 112")
})

test_that("rocregpostestimation Ex 5: wiedat2b nonparametric invroc + estat nproc pauc + r()/e()", {
  res <- run_manual_example(
    c(
      'use "wiedat2b.dta", clear',
      "rocreg d y1, invroc(.6) bseed(8378923) bootcc nodots",
      "matrix list e(b)",
      "estat nproc, pauc(.5)",
      "matrix list r(b)",
      "matrix list e(b)",
      "matrix list r(V)",
      "matrix list e(V)",
      'display "HAS_R_CI_N=" (colsof(r(ci_normal)))',
      'display "HAS_R_CI_P=" (colsof(r(ci_percentile)))',
      'display "HAS_R_CI_BC=" (colsof(r(ci_bc)))'
    ),
    data = c("wiedat2b")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header checks (manual pp. 12-13)
  expect_manual_output_match(res, "Number\\s+of\\s+strata\\s*=\\s*2")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*141")
  expect_manual_output_match(res, "Replications\\s*=\\s*1,000")
  expect_manual_output_match(res, "False-positive\\s+rate")
  expect_manual_output_match(res, "Partial\\s+area\\s+under\\s+the\\s+ROC\\s+curve")

  # Strict observed point estimates (manual pp. 12-13)
  expect_manual_row_approx(res, "^\\s*\\.6\\s+", c(0), tol = 1e-6, label = "invroc(.6) obs")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.3932462), tol = 1e-4, label = "pauc(.5) obs")

  # Bootstrap Bias, SE, and Normal CI
  expect_manual_row_approx(res, "^\\s*\\.6\\s+", c(0, 0.0149412, 0.0255885, -0.0501525, 0.0501525), tol = 0.02, label = "invroc(.6) N")
  expect_manual_row_approx(res, "^\\s*\\.5\\s+", c(0.3932462, 0.0011971, 0.0219031, 0.3503169, 0.4361755), tol = 0.02, label = "pauc(.5) N")

  # Stored matrices r(b), e(b), r(V), e(V) (manual p. 14)
  blk_rb <- lines_block(res, "r\\(b\\)\\[1,2\\]", "e\\(b\\)\\[1,1\\]")
  expect_manual_output_match(blk_rb, "invroc_1\\s+pauc_1")
  expect_manual_row_approx(blk_rb, "^\\s*y1\\s+", c(0, 0.39324619), tol = 1e-4, label = "r(b)")

  blk_eb <- lines_block(res, "e\\(b\\)\\[1,1\\]", "r\\(V\\)\\[2,2\\]")
  expect_manual_output_match(blk_eb, "invroc_1")
  expect_manual_row_approx(blk_eb, "^\\s*y1\\s+", c(0), tol = 1e-6, label = "e(b)")

  blk_rv <- lines_block(res, "r\\(V\\)\\[2,2\\]", "e\\(V\\)\\[1,1\\]")
  expect_manual_row_approx(blk_rv, "^\\s*y1:invroc_1\\s+", c(0.00065477), tol = 2e-4, label = "r(V)[1,1]")
  expect_manual_row_approx(blk_rv, "^\\s*y1:pauc_1\\s+", c(-0.00033586, 0.00047975), tol = 2e-4, label = "r(V)[2,]")

  blk_ev <- lines_block(res, "e\\(V\\)\\[1,1\\]")
  expect_manual_row_approx(blk_ev, "^\\s*y1:invroc_1\\s+", c(0.00065477), tol = 2e-4, label = "e(V)[1,1]")

  # Stored r() CI matrices documented in manual Stored results (p. 14)
  expect_identical(manual_num(res, "HAS_R_CI_N"), 2)
  expect_identical(manual_num(res, "HAS_R_CI_P"), 2)
  expect_identical(manual_num(res, "HAS_R_CI_BC"), 2)
})
