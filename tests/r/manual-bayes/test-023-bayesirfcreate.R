# Stata 19 Bayesian Analysis Reference Manual — bayesirf create
# https://www.stata.com/manuals/bayesbayesirfcreate.pdf
#
# Quick start:
#   bayesirf create myirf
#   bayesirf create myirf, set(myirfs) step(12) clevel(80) hpd
# Example 8 in bayes: var also uses order() after bayes: var.

test_that("Bayesian manual 023 bayesirfcreate: IRF results are created and saved in an IRF file", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace)",
      "bayesirf create birf2, step(12) set(birfex) ///",
      "  order(dln_inc dln_inv dln_consump) clevel(80) hpd",
      'display "IRF_FILE=" fileexists("birfex.irf")'
    ),
    data = "lutkepohl2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian vector autoregression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*71")
  expect_manual_output_match(res, "file birfex\\.irf created")
  expect_manual_output_match(res, "file birfex\\.irf now active")
  expect_manual_output_match(res, "file birfex\\.irf updated")
  expect_equal(manual_num(res, "IRF_FILE"), 1)
  expect_true(file.exists(file.path(res$workdir, "birfex.irf")))
})
