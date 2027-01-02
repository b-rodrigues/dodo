# Stata 19 Structural Equation Modeling Reference Manual — Example 42g
# https://www.stata.com/manuals/semexample42g.pdf
#
# One- and two-level mediation models (gsem_multmed.dta)

test_that("SEM Example 42g: one- and two-level mediation models", {
  res <- run_manual_example(
    c(
      'use "gsem_multmed.dta", clear',
      'display "EX42_SEM"',
      "sem (perform <- satis support) (satis <- support)",
      'display "SEM_LL=" %16.8f e(ll)',
      'display "EX42_TE"',
      "estat teffects",
      'display "EX42_G1"',
      "gsem (perform <- satis support) (satis <- support)",
      'display "G1_LL=" %16.8f e(ll)',
      "nlcom _b[perform:satis]*_b[satis:support]",
      "nlcom _b[perform:support]+_b[perform:satis]*_b[satis:support]",
      'display "EX42_G2"',
      "gsem (perform <- satis support M1[branch]) (satis <- support M2[branch]), cov(M1[branch]*M2[branch]@0)",
      'display "G2_LL=" %16.8f e(ll)',
      "nlcom _b[perform:satis]*_b[satis:support]",
      "nlcom _b[perform:support]+_b[perform:satis]*_b[satis:support]"
    ),
    data = "gsem_multmed"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX42_SEM", "EX42_TE")
  expect_manual_num_approx(res, "SEM_LL", -3779.9224, tol = 0.05)
  expect_manual_row_approx(s1, "^\\s*satis\\s+", c(0.8984401, 0.0251903), tol = 5e-3, label = "perform<-satis")
  expect_manual_row_approx(s1, "^\\s*support\\s+", c(0.6161077, 0.0303143), tol = 5e-3, occurrence = 1L, label = "perform<-support")

  te <- manual_section(res, "EX42_TE", "EX42_G1")
  expect_manual_row_approx(te, "^\\s*support\\s+", c(0.205648, 0.0280066), tol = 5e-3, occurrence = 3L, label = "indirect")
  expect_manual_row_approx(te, "^\\s*support\\s+", c(0.8217557, 0.0404579), tol = 5e-3, occurrence = 5L, label = "total")

  g1 <- manual_section(res, "EX42_G1", "EX42_G2")
  expect_manual_num_approx(res, "G1_LL", -2674.3421, tol = 0.05)
  expect_manual_row_approx(g1, "^\\s*_nl_1\\s+", c(0.205648, 0.0280066), tol = 5e-3, occurrence = 1L, label = "g1 indirect")
  expect_manual_row_approx(g1, "^\\s*_nl_1\\s+", c(0.8217557, 0.0404579), tol = 5e-3, occurrence = 2L, label = "g1 total")

  g2 <- manual_section(res, "EX42_G2")
  expect_manual_num_approx(res, "G2_LL", -1703.714, tol = 0.2)
  expect_manual_row_approx(g2, "^\\s*satis\\s+", c(0.604264, 0.0336398), tol = 5e-3, label = "g2 perform<-satis")
  expect_manual_row_approx(g2, "^\\s*_nl_1\\s+", c(0.1627062, 0.0141382), tol = 5e-3, occurrence = 1L, label = "g2 indirect")
  expect_manual_row_approx(g2, "^\\s*_nl_1\\s+", c(0.8608587, 0.0257501), tol = 5e-3, occurrence = 2L, label = "g2 total")
})
