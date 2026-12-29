# Stata 19 Bayesian Analysis Reference Manual — bayesirf table
# https://www.stata.com/manuals/bayesbayesirftable.pdf
#
# Quick start:
#   bayesirf table irf, impulse(y1) response(y2)
#   bayesirf table oirf, impulse(y1) response(y2) step(3)
#   bayesirf table oirf, impulse(y1) response(y2) step(3) individual

test_that("Bayesian manual 027 bayesirftable: IRF table reports posterior means and credible bounds", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) saving(bvar_mcmc) nomodelsummary: ///",
      "  var dln_inv dln_inc dln_consump if qtr>=tq(1961q2) & qtr<=tq(1978q4)",
      "bayesirf create birf1, step(8) set(birfex, replace)",
      "bayesirf table irf, impulse(dln_inv) response(dln_inc) step(3)",
      'display "T1_NCOLS=" r(ncols)',
      "bayesirf table oirf, impulse(dln_inv) response(dln_inc) step(3)",
      'display "T2_NCOLS=" r(ncols)',
      "bayesirf create birf2, step(8) set(birfex) order(dln_inc dln_inv dln_consump)",
      "bayesirf table oirf, impulse(dln_inv) response(dln_inc) step(3) individual",
      'display "T3_BIRF1_NCOLS=" r(birf1_ncols)',
      'display "T3_BIRF2_NCOLS=" r(birf2_ncols)'
    ),
    data = "lutkepohl2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Results from birf1")
  expect_manual_output_match(res, "Results from birf2")
  expect_manual_output_match(res, "Step\\s*(?:[|│])?\\s*irf\\b")
  expect_manual_output_match(res, "Lower\\s+Upper")
  expect_manual_output_match(res, "^\\s*0\\s*(?:[|│]\\s*)?[-.0-9]")
  expect_manual_output_match(res, "Posterior means reported")
  expect_manual_output_match(res, "95% equal-tailed credible lower and upper bounds reported")
  expect_manual_output_match(res, "irfname = birf1")
  expect_manual_output_match(res, "irfname = birf2")
  expect_manual_output_match(res, "impulse = dln_inv")
  expect_manual_output_match(res, "response = dln_inc")
  expect_manual_output_match(res, "Step\\s*(?:[|│])?\\s*oirf\\b")
  expect_equal(manual_num(res, "T1_NCOLS"), 1)
  expect_equal(manual_num(res, "T2_NCOLS"), 1)
  expect_equal(manual_num(res, "T3_BIRF1_NCOLS"), 1)
  expect_equal(manual_num(res, "T3_BIRF2_NCOLS"), 1)
  expect_manual_row_approx(
    res, "^\\s*0\\b\\s*(?:[|│]\\s*)?", c(0, 0, 0),
    tol = 1e-6, occurrence = 1L, label = "step 0 non-orth irf"
  )
  for (occ in c(2L, 3L)) {
    vals <- manual_row_numbers(res, "^\\s*0\\b\\s*(?:[|│]\\s*)?", min_cols = 3L, occurrence = occ)
    expect_true(length(vals) >= 3L, info = paste("Missing oirf step 0 row occurrence", occ, "\n", res$output))
    if (length(vals) >= 3L) {
      expect_true(all(is.finite(vals[1:3])) && vals[[2]] < vals[[3]],
                  info = paste("Malformed oirf step 0 row occurrence", occ, "\n", res$output))
    }
  }
  expect_manual_row_approx(
    res, "^\\s*0\\b\\s*(?:[|│]\\s*)?", c(0, 0, 0),
    tol = 1e-6, occurrence = 4L, label = "step 0 reordered birf2 oirf"
  )
  expect_equal(length(manual_all_row_numbers(res, "^\\s*3\\b\\s*(?:[|│]\\s*)?", min_cols = 3L)), 4L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*[4-8]\\b\\s*(?:[|│]\\s*)?", min_cols = 3L)), 0L)
})
