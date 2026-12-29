# Stata 19 Finite Mixture Models Reference Manual — estat lcprob
# https://www.stata.com/manuals/fmmestatlcprob.pdf
#
# Verifies classpr (default), classposteriorpr, nose, post, logit-transformed
# CIs, r()/e() stored results, marginsplot, and collect: prefix support.

test_that("FMM manual 024 estat lcprob: options, logit CIs, post, and marginsplot", {
  res <- run_manual_example(
    c(
      'use "stamp.dta", clear',
      "quietly fmm 3: regress thickness",
      'display "PR_BEGIN"',
      "estat lcprob",
      'display "PR_END"',
      'display "R_N=" %16.12g r(N)',
      'display "R_TITLE=" r(title)',
      'display "R_B1=" %16.12g el(r(b),1,1)',
      'display "R_B2=" %16.12g el(r(b),1,2)',
      'display "R_B3=" %16.12g el(r(b),1,3)',
      'display "R_TAB_COLS=" %16.12g colsof(r(table))',
      'marginsplot, name(mp_lcp, replace)',
      'graph export "mp_lcp.svg", replace',
      'display "POSTPR_BEGIN"',
      "estat lcprob, classposteriorpr",
      'display "POSTPR_END"',
      'display "PP_B1=" %16.12g el(r(b),1,1)',
      "estat lcprob, classposteriorpr post",
      'display "E_POSTPR=" e(classposteriorpr)',
      'display "E_PROP=" e(properties)',
      "quietly fmm 3: regress thickness",
      "collect clear",
      "collect: estat lcprob, nose",
      "estat lcprob, classpr post",
      'display "E_POSTPR_EMPTY=[" e(classposteriorpr) "]"',
      'display "E_POST_B1=" %16.12g _b[1.Class]',
      'display "E_POST_SE1=" %16.12g _se[1.Class]',
      "test 1.Class = 2.Class",
      'display "E_POST_TEST_P=" %16.12g r(p)',
      "capture noisily estat lcprob",
      'display "E_AFTER_POST_RC=" _rc'
    ),
    data = "stamp"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  pr <- manual_section(res, "PR_BEGIN", "PR_END")
  expect_manual_row_approx(pr, "^\\s*1\\s+", c(0.1942968, 0.0221242, 0.1545535, 0.2413428), tol = 1e-3)
  expect_manual_row_approx(pr, "^\\s*2\\s+", c(0.3688746, 0.0286318, 0.3147305, 0.4265356), tol = 1e-3)
  expect_manual_row_approx(pr, "^\\s*3\\s+", c(0.4368286, 0.027885, 0.383149, 0.49203), tol = 1e-3)

  expect_equal(manual_num(res, "R_N"), 485)
  expect_equal(manual_num(res, "R_TAB_COLS"), 3)
  expect_manual_plot_saved(res, "mp_lcp.svg")

  # Mean posterior probability equals prior probability by law of total probability
  expect_manual_num_approx(res, "PP_B1", 0.1942968, tol = 2e-3)
  expect_identical(manual_tag(res, "E_POSTPR"), "classposteriorpr")
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_identical(manual_tag(res, "E_POSTPR_EMPTY"), "[]")
  expect_manual_num_approx(res, "E_POST_B1", 0.1942968, tol = 2e-3)
  expect_true(manual_num(res, "E_POST_SE1") > 0)
  expect_true(is.finite(manual_num(res, "E_POST_TEST_P")))
  expect_equal(manual_num(res, "E_AFTER_POST_RC"), 321)
})
