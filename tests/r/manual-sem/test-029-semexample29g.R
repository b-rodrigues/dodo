# Stata 19 Structural Equation Modeling Reference Manual — Example 29g
# https://www.stata.com/manuals/semexample29g.pdf
#
# Two-parameter logistic IRT model (gsem_cfa.dta), coeflegend, difficulty/discrimination, predict

test_that("SEM Example 29g: 2-PL IRT model via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_cfa.dta", clear',
      'display "EX29_FIT"',
      "gsem (MathAb -> q1-q8), logit var(MathAb@1)",
      'display "EX29_LL=" %16.8f e(ll)',
      'display "EX29_LEG"',
      "gsem, coeflegend",
      "preserve",
      "drop _all",
      "set obs 8",
      'generate str question = "q" + strofreal(_n)',
      "generate diff = .",
      "generate disc = .",
      "forvalues i = 1/8 {",
      "  replace diff = -_b[q`i':_cons] / _b[q`i':MathAb] in `i'",
      "  replace disc = _b[q`i':MathAb] in `i'",
      "}",
      "format diff disc %9.4f",
      "egen rank_diff = rank(diff)",
      "egen rank_disc = rank(disc)",
      'display "EX29_TBL"',
      "list",
      "restore",
      "predict pr2pl*, pr",
      "predict ability2pl, latent(MathAb)"
    ),
    data = "gsem_cfa"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX29_FIT", "EX29_LEG")
  expect_manual_num_approx(res, "EX29_LL", -2637.3759, tol = 0.05)
  expect_manual_row_approx(f, "^\\s*MathAb\\s+", c(1.466636, 0.2488104), tol = 1e-2, occurrence = 1L, label = "q1 disc")
  expect_manual_row_approx(f, "^\\s*MathAb\\s+", c(0.5597118, 0.1377584), tol = 1e-2, occurrence = 2L, label = "q2 disc")
  expect_manual_row_approx(f, "^\\s*MathAb\\s+", c(0.4839501, 0.1310028), tol = 1e-2, occurrence = 4L, label = "q4 disc")

  tbl <- manual_section(res, "EX29_TBL")
  expect_manual_row_approx(tbl, "\\bq1\\s+", c(-0.0255, 1.4666, 3, 8), tol = 5e-3, label = "q1 diff/disc")
  expect_manual_row_approx(tbl, "\\bq2\\s+", c(0.8242, 0.5597, 8, 2), tol = 5e-3, label = "q2 diff/disc")
  expect_manual_row_approx(tbl, "\\bq3\\s+", c(-0.2094, 0.7324, 1, 3), tol = 5e-3, label = "q3 diff/disc")
})
