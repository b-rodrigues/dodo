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
  expect_manual_output_match(res, "5059\\.\\s+30\\s+\\.5209999\\s+\\.076013\\s+\\.3720171\\s+\\.6699827")
  expect_manual_output_match(res, "5060\\.\\s+40\\s+\\.6479176\\s+\\.0284218\\s+\\.592212\\s+\\.7036232")
  expect_manual_output_match(res, "5061\\.\\s+50\\s+\\.7601378\\s+\\.0794346\\s+\\.6044489\\s+\\.9158267")
  expect_manual_output_match(res, "5059\\.\\s+30\\s+\\.5209999\\s+\\.3625608\\s+\\.6615624")
  expect_manual_output_match(res, "5061\\.\\s+50\\s+\\.7601378\\s+\\.5836248\\s+\\.8910214")
  expect_manual_output_match(res, "5059\\.\\s+30\\s+\\.5209999\\s+\\.3733315\\s+\\.6669934")
  expect_manual_output_match(res, "5061\\.\\s+50\\s+\\.7601378\\s+\\.5738162\\s+\\.8882028")
})

