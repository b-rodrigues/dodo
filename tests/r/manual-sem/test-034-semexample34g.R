# Stata 19 Structural Equation Modeling Reference Manual — Example 34g
# https://www.stata.com/manuals/semexample34g.pdf
#
# Combined generalized responses (logit + poisson) and estat eform low ptl (gsem_lbw.dta)

test_that("SEM Example 34g: combined logit + poisson model", {
  res <- run_manual_example(
    c(
      'use "gsem_lbw.dta", clear',
      'display "EX34_FIT"',
      "gsem (low <- ptl age smoke ht lwt i.race ui, logit) (ptl <- age smoke ht, poisson)",
      'display "EX34_LL=" %16.8f e(ll)',
      'display "EX34_EFORM"',
      "estat eform low ptl"
    ),
    data = "gsem_lbw"
  )

  expect_identical(res$status, 0L, info = res$output)
  cf <- manual_section(res, "EX34_FIT", "EX34_EFORM")
  expect_manual_num_approx(res, "EX34_LL", -198.56178, tol = 0.02)
  expect_manual_row_approx(cf, "^\\s*ptl\\s+", c(0.5418366, 0.346249), tol = 5e-3, occurrence = 1L, label = "low ptl")
  expect_manual_row_approx(cf, "^\\s*smoke\\s+", c(0.9602534, 0.3396867), tol = 5e-3, occurrence = 2L, label = "ptl smoke")
  expect_manual_row_approx(cf, "^\\s*_cons\\s+", c(-2.985512, 0.7842174), tol = 1e-2, occurrence = 2L, label = "ptl cons")

  ef <- manual_section(res, "EX34_EFORM")
  expect_manual_row_approx(ef, "^\\s*smoke\\s+", c(2.612358, 0.8873835), tol = 1e-2, occurrence = 2L, label = "IRR ptl smoke")
})
