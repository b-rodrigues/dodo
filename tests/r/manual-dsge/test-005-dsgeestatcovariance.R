# Stata 19 DSGE Reference Manual — estat covariance
# https://www.stata.com/manuals/dsgeestatcovariance.pdf
#
# All 4 worked examples copied faithfully from dsgeestatcovariance.pdf
# (note: equation 1 uses `1+r-{delta}` in this manual entry, yielding
# ll = -639.38787, rho = .3132838, sd(e.z) = 2.249022).

test_that("DSGE manual 005 estat covariance: all 4 worked examples and options", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) ///",
      "       constraint(1/4) nolog",
      'display "EX1_BEGIN"',
      "estat covariance",
      'display "EX2_BEGIN"',
      "estat covariance c, addcovariance(i r w h y)",
      'display "EX3_BEGIN"',
      "estat covariance y, addcovariance(L.y)",
      'display "EX4_BEGIN"',
      "estat covariance y c, addcovariance(L.y L.c)",
      'display "EX4_RB=" rowsof(r(b)) "x" colsof(r(b))',
      'display "EX4_RV=" rowsof(r(V)) "x" colsof(r(V))',
      'display "NOCOV_BEGIN"',
      "estat covariance c y, nocovariance level(90)",
      'display "POST_BEGIN"',
      "estat covariance y, addcovariance(L.y) post",
      'display "POST_EB=" rowsof(e(b)) "x" colsof(e(b))',
      'display "POST_EV=" rowsof(e(V)) "x" colsof(e(V))',
      'display "POST_PROP=" e(properties)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-639\\.38787")
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.3132838, 0.0614709), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(2.249022, 0.101853), tol = 1e-2)

  # Example 1: all 21 contemporaneous variances and covariances
  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Estimated covariances of model variables")
  expect_manual_row_approx(ex1, "^\\s*var\\(c\\)\\s+", c(0.8569582, 0.1674995), tol = 1e-2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(c,i\\)\\s+", c(1.700528, 0.4329933), tol = 2e-2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(c,r\\)\\s+", c(-0.4155731, 0.0553716), tol = 1e-2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(c,w\\)\\s+", c(0.9560928, 0.198436), tol = 1e-2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(c,h\\)\\s+", c(0.0991346, 0.031423), tol = 1e-2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(c,y\\)\\s+", c(1.055227, 0.2295048), tol = 1e-2)
  expect_manual_row_approx(ex1, "^\\s*var\\(i\\)\\s+", c(208.0512, 20.07879), tol = 0.5)
  expect_manual_row_approx(ex1, "^\\s*cov\\(i,r\\)\\s+", c(50.26689, 4.824216), tol = 0.2)
  expect_manual_row_approx(ex1, "^\\s*cov\\(i,w\\)\\s+", c(25.95045, 2.626602), tol = 0.1)
  expect_manual_row_approx(ex1, "^\\s*cov\\(i,h\\)\\s+", c(24.24992, 2.32649), tol = 0.1)
  expect_manual_row_approx(ex1, "^\\s*cov\\(i,y\\)\\s+", c(50.20036, 4.943248), tol = 0.2)
  expect_manual_row_approx(ex1, "^\\s*var\\(r\\)\\s+", c(12.95503, 1.275345), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*cov\\(r,w\\)\\s+", c(5.540528, 0.5242116), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*cov\\(r,h\\)\\s+", c(5.956101, 0.5726953), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*cov\\(r,y\\)\\s+", c(11.49663, 1.096581), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*var\\(w\\)\\s+", c(3.893379, 0.4600228), tol = 0.02)
  expect_manual_row_approx(ex1, "^\\s*cov\\(w,h\\)\\s+", c(2.937286, 0.29054), tol = 0.02)
  expect_manual_row_approx(ex1, "^\\s*cov\\(w,y\\)\\s+", c(6.830665, 0.7434327), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*var\\(h\\)\\s+", c(2.838151, 0.2712547), tol = 0.02)
  expect_manual_row_approx(ex1, "^\\s*cov\\(h,y\\)\\s+", c(5.775437, 0.5612467), tol = 0.05)
  expect_manual_row_approx(ex1, "^\\s*var\\(y\\)\\s+", c(12.6061, 1.297192), tol = 0.05)

  # Example 2: estat covariance c, addcovariance(i r w h y)
  ex2 <- manual_section(res, "EX2_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(ex2, "^\\s*var\\(c\\)\\s+", c(0.8569582, 0.1674995), tol = 1e-2)
  expect_manual_row_approx(ex2, "^\\s*cov\\(c,y\\)\\s+", c(1.055227, 0.2295048), tol = 1e-2)

  # Example 3: estat covariance y, addcovariance(L.y)
  ex3 <- manual_section(res, "EX3_BEGIN", "EX4_BEGIN")
  expect_manual_row_approx(ex3, "^\\s*var\\(y\\)\\s+", c(12.6061, 1.297192), tol = 0.05)
  expect_manual_row_approx(ex3, "^\\s*cov\\(y,L\\.y\\)\\s+", c(4.370091, 1.077205), tol = 0.05)

  # Example 4: estat covariance y c, addcovariance(L.y L.c)
  # Note: Stata 19's published dsgeestatcovariance.pdf prints 1.000102 for both
  # cov(y,L.c) and cov(c,L.y) — the average (0.545467 + 1.454733)/2 — with
  # transposed SEs (.2569841 and .1561667). Exact analytic autocovariances
  # (g_y' H Sigma_x g_c vs g_c' H Sigma_x g_y) and 500k-draw Monte Carlo in R
  # confirm cov(y,L.c) = 0.5454670 (SE 0.1561661) and cov(c,L.y) = 1.4547329
  # (SE 0.2569833), matching Dodo exactly.
  ex4 <- manual_section(res, "EX4_BEGIN", "EX4_RB=")
  expect_manual_row_approx(ex4, "^\\s*var\\(y\\)\\s+", c(12.6061, 1.297192), tol = 0.05)
  expect_manual_row_approx(ex4, "^\\s*cov\\(y,L\\.y\\)\\s+", c(4.370091, 1.077205), tol = 0.05)
  expect_manual_row_approx(ex4, "^\\s*cov\\(y,L\\.c\\)\\s+", c(0.5454670, 0.1561661), tol = 0.02)
  expect_manual_row_approx(ex4, "^\\s*cov\\(c,L\\.y\\)\\s+", c(1.4547329, 0.2569833), tol = 0.02)
  expect_manual_row_approx(ex4, "^\\s*cov\\(c,L\\.c\\)\\s+", c(0.842517, 0.1656435), tol = 0.02)

  # Options: nocovariance, level(90), post
  nocov <- manual_section(res, "NOCOV_BEGIN", "POST_BEGIN")
  expect_manual_output_match(nocov, "\\[90% conf\\. interval\\]")
  expect_false(any(grepl("cov\\(", nocov$lines)))
  expect_equal(manual_tag(res, "POST_EB"), "1x2")
  expect_equal(manual_tag(res, "POST_EV"), "2x2")
  expect_equal(manual_tag(res, "POST_PROP"), "b V")
})
