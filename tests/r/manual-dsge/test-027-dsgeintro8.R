# Stata 19 DSGE Reference Manual — Intro 8: Wald tests vary with nonlinear transforms
# https://www.stata.com/manuals/dsgeintro8.pdf

test_that("DSGE manual 027 Intro 8: Wald tests differ while LR tests are invariant", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state)",
      'display "TESTNL_BEGIN"',
      "testnl 1/_b[beta] = 1.5",
      'display "TESTNL_CHI2=" %12.6f r(chi2)',
      'display "TESTNL_P=" %12.6f r(p)',
      'display "TEST_BEGIN"',
      "test _b[beta] =2/3",
      'display "TEST_CHI2=" %12.6f r(chi2)',
      'display "TEST_P=" %12.6f r(p)',
      "dsge",
      "estimates store unconstrained",
      "constraint 1 _b[beta] = 2/3",
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), ///",
      "     constraint(1)",
      'display "C1_LL=" %16.10g e(ll)',
      "estimates store constrained",
      'display "LR1_BEGIN"',
      "lrtest unconstrained constrained",
      'display "LR1_CHI2=" %12.6f r(chi2)',
      'display "LR1_P=" %12.6f r(p)',
      "dsge (p = 1/{gamma}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = ({gamma})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), ///",
      "     from(gamma=2 kappa=0.15 rhou=0.75 rhoz=0.95)",
      'display "U2_LL=" %16.10g e(ll)',
      "estimates store unconstrained2",
      "constraint 2 _b[gamma] = 1.5",
      "dsge (p = 1/{gamma}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = ({gamma})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), ///",
      "     constraint(2)",
      'display "C2_LL=" %16.10g e(ll)',
      "estimates store constrained2",
      'display "LR2_BEGIN"',
      "lrtest unconstrained2 constrained2",
      'display "LR2_CHI2=" %12.6f r(chi2)',
      'display "LR2_P=" %12.6f r(p)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "TESTNL_CHI2", 2.24, tol = 0.05)
  expect_manual_num_approx(res, "TESTNL_P", 0.1342, tol = 0.01)
  expect_manual_num_approx(res, "TEST_CHI2", 3.76, tol = 0.05)
  expect_manual_num_approx(res, "TEST_P", 0.0524, tol = 0.01)
  expect_manual_num_approx(res, "C1_LL", -755.11003, tol = 5e-3)
  expect_manual_num_approx(res, "U2_LL", -753.57131, tol = 5e-3)
  expect_manual_num_approx(res, "C2_LL", -755.11003, tol = 5e-3)
  expect_manual_num_approx(res, "LR1_CHI2", 3.08, tol = 0.02)
  expect_manual_num_approx(res, "LR1_P", 0.0794, tol = 0.005)
  expect_manual_num_approx(res, "LR2_CHI2", 3.08, tol = 0.02)
  expect_manual_num_approx(res, "LR2_P", 0.0794, tol = 0.005)
})
