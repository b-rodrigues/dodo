# Stata 19 Structural Equation Modeling Reference Manual — Example 1
# https://www.stata.com/manuals/semexample1.pdf
#
# Single-factor measurement model (sem_1fmm.dta):
# - sem (x1 x2 x3 x4 <- X)
# - sem (x1 x2 x3 x4 <- X), vce(sbentler)
# - gsem (x1 x2 x3 x4 <- X)

test_that("SEM Example 1: single-factor measurement model (sem, sbentler, gsem)", {
  res <- run_manual_example(
    c(
      'use "sem_1fmm.dta", clear',
      "summarize",
      "notes",
      'display "EX1_SEM"',
      "sem (x1 x2 x3 x4 <- X)",
      'display "SEM_N=" e(N)',
      'display "SEM_LL=" %16.8f e(ll)',
      'display "SEM_CHI2=" %12.4f e(chi2_ms)',
      'display "SEM_DF=" e(df_ms)',
      'display "SEM_P=" %12.6f e(p_ms)',
      'display "SEM_CMD=" e(cmd)',
      'display "SEM_METHOD=" e(method)',
      'display "EX1_SB"',
      "sem (x1 x2 x3 x4 <- X), vce(sbentler)",
      'display "SB_CHI2=" %12.4f e(chi2sb_ms)',
      'display "SB_P=" %12.6f e(psb_ms)',
      'display "EX1_GSEM"',
      "gsem (x1 x2 x3 x4 <- X)",
      'display "GSEM_N=" e(N)',
      'display "GSEM_LL=" %16.8f e(ll)',
      'display "GSEM_CMD=" e(cmd)'
    ),
    data = "sem_1fmm"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_SEM", "EX1_SB")
  expect_manual_output_match(s1, "Structural equation model\\s+Number of obs\\s*=\\s*500")
  expect_manual_output_match(s1, "Log likelihood\\s*=\\s*-8487\\.2337")
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(99.518, 0.6412888, 155.18, 0.000), tol = 1e-2, occurrence = 1L, label = "x1 _cons")
  expect_manual_row_approx(s1, "^\\s*X\\s+", c(1.033249, 0.0723898, 14.27, 0.000), tol = 1e-2, occurrence = 2L, label = "x2 X")
  expect_manual_row_approx(s1, "^\\s*X\\s+", c(1.063876, 0.0729725, 14.58, 0.000), tol = 1e-2, occurrence = 3L, label = "x3 X")
  expect_manual_row_approx(s1, "^\\s*X\\s+", c(7.276754, 0.4277638, 17.01, 0.000), tol = 2e-2, occurrence = 4L, label = "x4 X")
  expect_manual_row_approx(s1, "var\\(e\\.x1\\)", c(115.6865, 7.790423), tol = 0.05, label = "var(e.x1)")
  expect_manual_row_approx(s1, "var\\(e\\.x2\\)", c(105.0445, 7.38755), tol = 0.05, label = "var(e.x2)")
  expect_manual_row_approx(s1, "var\\(e\\.x3\\)", c(101.2572, 7.17635), tol = 0.05, label = "var(e.x3)")
  expect_manual_row_approx(s1, "var\\(e\\.x4\\)", c(144.0406, 145.2887), tol = 0.2, label = "var(e.x4)")
  expect_manual_row_approx(s1, "var\\(X\\)", c(89.93921, 11.07933), tol = 0.05, label = "var(X)")
  expect_manual_num_approx(res, "SEM_N", 500, tol = 0)
  expect_manual_num_approx(res, "SEM_LL", -8487.2337, tol = 1e-2)
  expect_manual_num_approx(res, "SEM_CHI2", 1.46, tol = 0.02)
  expect_manual_num_approx(res, "SEM_DF", 2, tol = 0)
  expect_manual_num_approx(res, "SEM_P", 0.4827, tol = 5e-3)
  expect_equal(manual_tag(res, "SEM_CMD"), "sem")
  expect_equal(manual_tag(res, "SEM_METHOD"), "ml")

  sb <- manual_section(res, "EX1_SB", "EX1_GSEM")
  expect_manual_output_match(sb, "Satorra-\\s*Bentler")
  expect_manual_row_approx(sb, "^\\s*X\\s+", c(1.033249, 0.0767608), tol = 1e-2, occurrence = 2L, label = "SB x2 X")
  expect_manual_row_approx(sb, "^\\s*X\\s+", c(7.276754, 0.4386592), tol = 2e-2, occurrence = 4L, label = "SB x4 X")
  expect_manual_num_approx(res, "SB_CHI2", 1.59, tol = 0.05)
  expect_manual_num_approx(res, "SB_P", 0.4526, tol = 0.02)

  gs <- manual_section(res, "EX1_GSEM")
  expect_manual_output_match(gs, "Generalized structural equation model\\s+Number of obs\\s*=\\s*500")
  expect_manual_num_approx(res, "GSEM_N", 500, tol = 0)
  expect_manual_num_approx(res, "GSEM_LL", -8487.2337, tol = 0.05)
  expect_equal(manual_tag(res, "GSEM_CMD"), "gsem")
  expect_manual_row_approx(gs, "^\\s*X\\s+", c(1.033249, 0.0723898), tol = 1e-2, occurrence = 2L, label = "gsem x2 X")
  expect_manual_row_approx(gs, "^\\s*X\\s+", c(7.276753, 0.4277636), tol = 2e-2, occurrence = 4L, label = "gsem x4 X")
  expect_manual_row_approx(gs, "var\\(X\\)", c(89.93923, 11.07933), tol = 0.1, label = "gsem var(X)")
})
