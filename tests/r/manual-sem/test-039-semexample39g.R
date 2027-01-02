# Stata 19 Structural Equation Modeling Reference Manual — Example 39g
# https://www.stata.com/manuals/semexample39g.pdf
#
# Three-level model (gsem_melanoma.dta): nbreg and poisson + lrtest

test_that("SEM Example 39g: three-level nbreg and poisson models with lrtest", {
  res <- run_manual_example(
    c(
      'use "gsem_melanoma.dta", clear',
      'display "EX39_NB"',
      "gsem (deaths <- uv M1[nation] M2[nation>region]), nbreg exposure(expected)",
      'display "NB_LL=" %16.8f e(ll)',
      "estimates store nbreg",
      'display "EX39_PO"',
      "gsem (deaths <- uv M1[nation] M2[nation>region]), poisson exposure(expected)",
      'display "PO_LL=" %16.8f e(ll)',
      "estimates store poisson",
      'display "EX39_LR"',
      "lrtest nbreg poisson",
      'display "LR_CHI2=" %12.4f r(chi2)'
    ),
    data = "gsem_melanoma"
  )

  expect_identical(res$status, 0L, info = res$output)

  nb <- manual_section(res, "EX39_NB", "EX39_PO")
  expect_manual_num_approx(res, "NB_LL", -1086.3902, tol = 0.5)
  expect_manual_row_approx(nb, "^\\s*uv\\s+", c(-0.0335933, 0.0113725), tol = 5e-3, label = "nb uv")
  expect_manual_row_approx(nb, "lnalpha", c(-4.182603, 0.3415036), tol = 0.1, label = "nb lnalpha")

  po <- manual_section(res, "EX39_PO", "EX39_LR")
  expect_manual_num_approx(res, "PO_LL", -1095.31, tol = 0.5)
  expect_manual_row_approx(po, "^\\s*uv\\s+", c(-0.0282041, 0.0113998), tol = 5e-3, label = "po uv")

  expect_manual_num_approx(res, "LR_CHI2", 17.84, tol = 0.5)
})
