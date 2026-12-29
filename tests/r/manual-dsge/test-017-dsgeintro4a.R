# Stata 19 DSGE Reference Manual — Intro 4a: Specifying a shock on a control variable
# https://www.stata.com/manuals/dsgeintro4a.pdf

test_that("DSGE manual 017 Intro 4a: shock on control variable via empty state RHS", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (c = (1-{h})*(w) + {h}*F.c + z) ///",
      "     (n = w - {gamma}*c) ///",
      "     (F.w = {rho}*w, state) ///",
      "     (F.z = , state)",
      'display "LL=" %16.10g e(ll)',
      'display "N=" e(N)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N"), 244)
  expect_manual_num_approx(res, "LL", -1131.2826, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*h\\s+", c(0.7642505, 0.0360272), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*gamma\\s+", c(0.2726181, 0.1059468), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.6545212, 0.0485627), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.w\\)\\s+", c(2.904762, 0.1958651), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(2.077219, 0.1400659), tol = 1e-2)
})
