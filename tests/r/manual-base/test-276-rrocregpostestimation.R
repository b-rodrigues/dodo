# Stata 19 Base Reference Manual — rocregpostestimation
# https://www.stata.com/manuals/rrocregpostestimation.pdf
#
#   use "nnhs.dta"
#   rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1)
#   set obs 5061
#   quietly replace currage = 30 in 5059
#   quietly replace currage = 40 in 5060
#   quietly replace currage = 50 in 5061
#   predict predAUC in 5059/5061, auc se(seAUC) ci(cin) bfile(nnhs2y1)
#   list currage predAUC seAUC cin* in 5059/5061
#   drop *AUC*
#   predict predAUC in 5059/5061, auc se(seAUC) ci(cip) bfile(nnhs2y1) btype(p)
#   list currage predAUC cip* in 5059/5061
#   drop *AUC*
#   predict predAUC in 5059/5061, auc se(seAUC) ci(cibc) bfile(nnhs2y1) btype(bc)
#   list currage predAUC cibc* in 5059/5061

test_that("rocregpostestimation: manual example output", {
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
    )
    , data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: point AUC estimates (.5209999, .6479176, .7601378) match Stata exactly;
  # bootstrap SEs and CIs differ slightly (~0.005-0.02) due to RNG draw stream.
  expect_manual_row_approx(res, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.076013, 0.3720171, 0.6699827), tol = 0.03, label = "cin 5059")
  expect_manual_row_approx(res, "^\\s*5060\\.\\s+40\\s+", c(0.6479176, 0.0284218, 0.592212, 0.7036232), tol = 0.03, label = "cin 5060")
  expect_manual_row_approx(res, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.0794346, 0.6044489, 0.9158267), tol = 0.03, label = "cin 5061")
  expect_manual_row_approx(res, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.3625608, 0.6615624), tol = 0.03, label = "cip 5059")
  expect_manual_row_approx(res, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.5836248, 0.8910214), tol = 0.03, label = "cip 5061")
  expect_manual_row_approx(res, "^\\s*5059\\.\\s+30\\s+", c(0.5209999, 0.3733315, 0.6669934), tol = 0.03, label = "cibc 5059")
  expect_manual_row_approx(res, "^\\s*5061\\.\\s+50\\s+", c(0.7601378, 0.5738162, 0.8882028), tol = 0.03, label = "cibc 5061")
})

