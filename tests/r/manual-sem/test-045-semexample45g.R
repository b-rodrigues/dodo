# Stata 19 Structural Equation Modeling Reference Manual — Example 45g
# https://www.stata.com/manuals/semexample45g.pdf
#
# Heckman selection model via gsem + nlcom (gsem_womenwk.dta)

test_that("SEM Example 45g: Heckman selection model via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_womenwk.dta", clear',
      "generate selected = 0 if wage < .",
      "generate notselected = 0 if wage >= .",
      "tabulate selected notselected, missing",
      'display "EX45_FIT"',
      "gsem (wage <- educ age L) (selected <- married children educ age L@1, family(gaussian, udepvar(notselected))), var(L@1 e.wage@a e.selected@a)",
      'display "EX45_LL=" %16.8f e(ll)',
      'display "EX45_N=" e(N)',
      'display "EX45_NL1"',
      "nlcom (sigma: sqrt(_b[/var(e.wage)] + _b[wage:L]^2)) (rho: _b[wage:L]/(sqrt((_b[/var(e.wage)]+1)*(_b[/var(e.wage)] + _b[wage:L]^2))))",
      'display "EX45_NL2"',
      "nlcom (married: _b[selected:married]/sqrt(_b[/var(e.wage)]+1)) (children: _b[selected:children]/sqrt(_b[/var(e.wage)]+1)) (educ: _b[selected:educ]/sqrt(_b[/var(e.wage)]+1)) (age: _b[selected:age]/sqrt(_b[/var(e.wage)]+1))"
    ),
    data = "gsem_womenwk"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX45_FIT", "EX45_NL1")
  expect_manual_num_approx(res, "EX45_N", 2000, tol = 0)
  expect_manual_num_approx(res, "EX45_LL", -5178.3046, tol = 0.5)
  expect_manual_row_approx(f, "^\\s*educ\\s+", c(0.9899512, 0.0532552), tol = 0.02, occurrence = 1L, label = "wage educ")
  expect_manual_row_approx(f, "^\\s*age\\s+", c(0.2131282, 0.020602), tol = 0.01, occurrence = 1L, label = "wage age")
  expect_manual_row_approx(f, "^\\s*L\\s+", c(5.923736, 0.1846818), tol = 0.05, occurrence = 1L, label = "wage L")

  nl1 <- manual_section(res, "EX45_NL1", "EX45_NL2")
  expect_manual_row_approx(nl1, "^\\s*sigma\\s+", c(6.004758, 0.1656471), tol = 0.05, label = "sigma")
  expect_manual_row_approx(nl1, "^\\s*rho\\s+", c(0.703489, 0.0511861), tol = 0.02, label = "rho")

  nl2 <- manual_section(res, "EX45_NL2")
  expect_manual_row_approx(nl2, "^\\s*married\\s+", c(0.445177, 0.0673953), tol = 0.02, label = "sel married")
  expect_manual_row_approx(nl2, "^\\s*children\\s+", c(0.4387126, 0.0277788), tol = 0.02, label = "sel children")
})
