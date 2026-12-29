# Stata 19 DSGE Reference Manual — Intro 4e: Including a second-order lag of a control
# https://www.stata.com/manuals/dsgeintro4e.pdf

test_that("DSGE manual 021 Intro 4e: second-order lag of control variable", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (n = {b1}*L2n + w - {gamma}*c) ///",
      "     (c = (1-{h})*w + {h}*F.c + r) ///",
      "     (F.w = {rho}*w, state) ///",
      "     (F.r = , state) ///",
      "     (F.L2n = Ln, state noshock) ///",
      "     (F.Ln = n, state noshock)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -1129.0181, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*b1\\s+", c(0.1320846, 0.0608727), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*gamma\\s+", c(0.3609253, 0.1298388), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*h\\s+", c(0.7238121, 0.0406724), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.6177969, 0.0533568), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.w\\)\\s+", c(3.0338, 0.2423858), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.r\\)\\s+", c(1.970288, 0.1574528), tol = 1e-2)
})
