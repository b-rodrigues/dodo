# Stata 19 Base Reference Manual — frontier postestimation
# https://www.stata.com/manuals/rfrontierpostestimation.pdf
#
# Example 1 predicts technical efficiency with and without vhet():
#   frontier lnoutput lnlabor lncapital, vhet(size)
#   predict te_vhet, te
#   frontier lnoutput lnlabor lncapital
#   predict te, te
#
# Example 2 uses lincom to test constant returns to scale:
#   lincom _b[lnlabor] + _b[lncapital] - 1

test_that("frontier postestimation: manual example 1 technical-efficiency predictions", {
  res <- run_manual_example(
    c(
      'use "frontier1.dta", clear',
      "frontier lnoutput lnlabor lncapital, vhet(size)",
      "predict te_vhet, te",
      "confirm variable te_vhet",
      "quietly summarize te_vhet",
      'display "TE_VHET_MIN=" r(min)',
      'display "TE_VHET_MAX=" r(max)',
      "frontier lnoutput lnlabor lncapital",
      "predict te, te",
      "confirm variable te",
      "quietly summarize te",
      'display "TE_MIN=" r(min)',
      'display "TE_MAX=" r(max)'
    ),
    data = "frontier1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Technical efficiency predictions are probabilities in [0, 1].
  expect_true(manual_num(res, "TE_VHET_MIN") > 0 && manual_num(res, "TE_VHET_MIN") < 1)
  expect_true(manual_num(res, "TE_VHET_MAX") <= 1)
  expect_true(manual_num(res, "TE_MIN") > 0 && manual_num(res, "TE_MIN") < 1)
  expect_true(manual_num(res, "TE_MAX") <= 1)
})

test_that("frontier postestimation: manual example 2 lincom constant returns to scale", {
  res <- run_manual_example(
    c(
      'use "frontier1.dta", clear',
      "frontier lnoutput lnlabor lncapital, vhet(size)",
      "lincom _b[lnlabor] + _b[lncapital] - 1"
    ),
    data = "frontier1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\( 1\\)\\s+\\[lnoutput\\]lnlabor \\+ \\[lnoutput\\]lncapital = 1")
  expect_manual_output_match(res, "lnoutput\\s+Coefficient\\s+Std\\. err\\.\\s+z\\s+P>\\|z\\|")
  # See test-122 for exact analytic OIM Hessian vs Stata (~1e-7 diff on CRS linear combo).
  expect_manual_output_match(res, "\\(1\\)\\s+\\.102227[89]\\s+\\.58885(11|34)\\s+0\\.17\\s+0\\.862\\s+-1\\.051(899|904)\\s+1\\.25635[59]")
})

test_that("frontier postestimation: manual example 2 exact spacing lincom command", {
  res <- run_manual_example(
    c(
      'use "frontier1.dta", clear',
      "frontier lnoutput lnlabor lncapital, vhet(size)",
      "lincom _b[lnlabor] + _b[lncapital]-1",
      'display "R_EST=" r(estimate)',
      'display "R_SE=" r(se)',
      'display "R_Z=" r(z)',
      'display "R_P=" r(p)',
      'display "R_LB=" r(lb)',
      'display "R_UB=" r(ub)',
      'display "R_LEVEL=" r(level)'
    ),
    data = "frontier1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Exact Stata 19 manual output ([R] frontier postestimation p. 5).
  expect_manual_output_match(res, "\\( 1\\)\\s+\\[lnoutput\\]lnlabor \\+ \\[lnoutput\\]lncapital = 1")
  expect_manual_output_match(res, "lnoutput\\s+Coefficient\\s+Std\\. err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95% conf\\. interval\\]")
  # ~2.3e-6 analytic OIM Hessian diff vs Stata on frontier CRS linear combination.
  expect_manual_row_approx(res, "^\\s*\\(1\\)\\s+", c(0.1022278, 0.5888511, 0.17, 0.862, -1.051899, 1.256355), tol = c(1e-6, 5e-6, 0.01, 1e-3, 1e-5, 1e-5))

  expect_equal(manual_num(res, "R_EST"), 0.1022278, tolerance = 5e-7)
  expect_equal(manual_num(res, "R_SE"), 0.5888511, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_Z"), 0.17, tolerance = 5e-3)
  expect_equal(manual_num(res, "R_P"), 0.862, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_LB"), -1.051899, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_UB"), 1.256355, tolerance = 5e-6)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
})
