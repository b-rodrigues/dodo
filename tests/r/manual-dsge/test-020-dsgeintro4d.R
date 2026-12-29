# Stata 19 DSGE Reference Manual — Intro 4d: Expectation more than one period ahead
# https://www.stata.com/manuals/dsgeintro4d.pdf

test_that("DSGE manual 020 Intro 4d: two-period-ahead expectation via unobserved control", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (c   = (1-{h})*(w) + {h}*F.fc + r) ///",
      "     (n   = w - {gamma}*c) ///",
      "     (fc = F.c, unobserved) ///",
      "     (F.w = {rho_w}*w, state) ///",
      "     (F.r = {rho_r}*r, state)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -1129.9357, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*h\\s+", c(0.6617911, 0.0427917), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*gamma\\s+", c(0.273381, 0.1120734), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_w\\s+", c(0.654523, 0.0485628), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho_r\\s+", c(0.1050387, 0.0638171), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.w\\)\\s+", c(2.905807, 0.2023203), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.r\\)\\s+", c(2.049915, 0.1437862), tol = 1e-2)
})
