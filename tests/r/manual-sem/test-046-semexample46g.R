# Stata 19 Structural Equation Modeling Reference Manual — Example 46g
# https://www.stata.com/manuals/semexample46g.pdf
#
# Endogenous treatment-effects model via gsem + nlcom (gsem_union3.dta)

test_that("SEM Example 46g: endogenous treatment-effects model via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_union3.dta", clear',
      "generate llunion = 0 if union == 1",
      "generate ulunion = 0 if union == 0",
      'display "EX46_FIT"',
      "gsem (wage <- age grade i.smsa i.black tenure 1.union L) (llunion <- i.black tenure i.south L@1, family(gaussian, udepvar(ulunion))), var(L@1 e.wage@a e.llunion@a)",
      'display "EX46_LL=" %16.8f e(ll)',
      'display "EX46_N=" e(N)',
      'display "EX46_NL"',
      "nlcom (rho: _b[wage:L]/(sqrt(_b[/var(e.wage)] + 1)*sqrt(_b[/var(e.wage)] + _b[wage:L]^2)))"
    ),
    data = "gsem_union3"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX46_FIT", "EX46_NL")
  expect_manual_num_approx(res, "EX46_N", 1210, tol = 0)
  expect_manual_num_approx(res, "EX46_LL", -3051.575, tol = 0.5)
  expect_manual_row_approx(f, "1\\.union", c(2.945816, 0.2749549), tol = 0.05, label = "treatment 1.union")
  expect_manual_row_approx(f, "^\\s*L\\s+", c(-1.706795, 0.1288024), tol = 0.05, occurrence = 1L, label = "wage L")

  nl <- manual_section(res, "EX46_NL")
  expect_manual_row_approx(nl, "^\\s*rho\\s+", c(-0.574648, 0.060969), tol = 0.02, label = "rho")
})
