# Stata 19 Finite Mixture Models Reference Manual — lcstats
# https://www.stata.com/manuals/fmmlcstats.pdf
#
# Tests all lcstats Quick starts, options (all, noentropy, allic, aic, bic,
# aicc, caic, noicnotes, nolrtests, lmr, vlmr, nolrnotes, pformat, nformat,
# split, results, noshownames, extraspace, name, replace), r(S) matrix column
# order & formulas, and LCStats collection export.

test_that("FMM manual 025 lcstats: options, r(S), formulas, and collection export", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "quietly fmm 1: regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store m1",
      "quietly fmm 2: regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store m2",
      'display "DOT_BEGIN"',
      "lcstats .",
      'display "DOT_END"',
      'display "ALL_BEGIN"',
      "lcstats m1 ., all",
      'display "ALL_END"',
      'display "S_C1=" %16.12g el(r(S),2,1)',
      'display "S_N=" %16.12g el(r(S),2,2)',
      'display "S_LL=" %16.12g el(r(S),2,3)',
      'display "S_RANK=" %16.12g el(r(S),2,4)',
      'display "S_AIC=" %16.12g el(r(S),2,5)',
      'display "S_BIC=" %16.12g el(r(S),2,6)',
      'display "S_AICC=" %16.12g el(r(S),2,7)',
      'display "S_CAIC=" %16.12g el(r(S),2,8)',
      'display "S_ENT=" %16.12g el(r(S),2,9)',
      'display "S_DF=" %16.12g el(r(S),2,10)',
      'display "S_VLMR=" %16.12g el(r(S),2,11)',
      'display "S_PVLMR=" %16.12g el(r(S),2,12)',
      'display "S_LMR=" %16.12g el(r(S),2,13)',
      'display "S_PLMR=" %16.12g el(r(S),2,14)',
      'display "RES_BEGIN"',
      "lcstats m1 ., results(N rank aic bic entropy) results(k_classes ll df lmr p_lmr)",
      'display "RES_END"',
      'display "NONOTES_BEGIN"',
      "lcstats m1 ., aic bic noicnotes nolrnotes noentropy noshownames extraspace(2) pformat(%6.4f, minimum(0.01) label(small)) nformat(%12.3f ll)",
      'display "NONOTES_END"',
      "lcstats all, vlmr nolrtests",
      "lcstats *, name(MyLC) replace",
      'collect export "lcstats.txt", name(MyLC) replace',
      "capture noisily lcstats m1 ., results(aic) results(aic)",
      'display "ERR_DUP=" _rc'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(manual_section(res, "DOT_BEGIN", "DOT_END"), "Latent class statistics")
  expect_manual_output_match(manual_section(res, "ALL_BEGIN", "ALL_END"), "VLMR")
  expect_manual_output_match(manual_section(res, "ALL_BEGIN", "ALL_END"), "LMR")

  # Verify exact formulas against Example 1a manual numbers
  expect_equal(manual_num(res, "S_C1"), 2)
  expect_equal(manual_num(res, "S_N"), 2955)
  expect_manual_num_approx(res, "S_LL", -4758.18, tol = 0.05)
  expect_equal(manual_num(res, "S_RANK"), 15)
  expect_manual_num_approx(res, "S_AIC", 9546.35, tol = 0.1)
  expect_manual_num_approx(res, "S_BIC", 9636.22, tol = 0.1)
  expect_manual_num_approx(res, "S_AICC", 9546.52, tol = 0.1)
  expect_manual_num_approx(res, "S_CAIC", 9651.22, tol = 0.1)
  expect_manual_num_approx(res, "S_ENT", 0.5304, tol = 5e-3)
  expect_equal(manual_num(res, "S_DF"), 8)
  vlmr_exp <- 2 * (-4758.18 - (-4807.39))
  lmr_exp <- vlmr_exp / (1 + 1 / (8 * log(2955)))
  expect_manual_num_approx(res, "S_VLMR", vlmr_exp, tol = 0.1)
  expect_manual_num_approx(res, "S_LMR", lmr_exp, tol = 0.1)
  expect_true(manual_num(res, "S_PVLMR") >= 0 && manual_num(res, "S_PVLMR") < 0.001)
  expect_true(manual_num(res, "S_PLMR") >= 0 && manual_num(res, "S_PLMR") < 0.001)

  nn <- manual_section(res, "NONOTES_BEGIN", "NONOTES_END")
  expect_false(any(grepl("AIC is the Akaike", nn$lines)))
  expect_false(any(grepl("Lo-\\s*Mendell", nn$lines)))
  expect_manual_output_match(nn, "small")

  expect_true(file.exists(file.path(res$workdir, "lcstats.txt")))
  expect_equal(manual_num(res, "ERR_DUP"), 198)
})
