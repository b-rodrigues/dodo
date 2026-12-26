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
      "use \"nnhs.dta\"",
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
  # no numeric manual output pattern extracted
})

test_that("rocregpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nnhs")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

