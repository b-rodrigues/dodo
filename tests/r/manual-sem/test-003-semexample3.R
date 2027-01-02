# Stata 19 Structural Equation Modeling Reference Manual — Example 3
# https://www.stata.com/manuals/semexample3.pdf
#
# Two-factor measurement model using SSD (sem_2fmm.dta):
# - ssd describe
# - sem (Affective -> a1 a2 a3 a4 a5) (Cognitive -> c1 c2 c3 c4 c5)
# - sem, standardized
# - estat eqgof

test_that("SEM Example 3: two-factor measurement model on SSD", {
  res <- run_manual_example(
    c(
      'use "sem_2fmm.dta", clear',
      "ssd describe",
      'display "EX3_FIT"',
      "sem (Affective -> a1 a2 a3 a4 a5) (Cognitive -> c1 c2 c3 c4 c5)",
      'display "EX3_LL=" %16.8f e(ll)',
      'display "EX3_CHI2=" %12.4f e(chi2_ms)',
      'display "EX3_DF=" e(df_ms)',
      'display "EX3_P=" %12.6f e(p_ms)',
      'display "EX3_STD"',
      "sem, standardized",
      'display "EX3_EQGOF"',
      "estat eqgof"
    ),
    data = "sem_2fmm"
  )

  expect_identical(res$status, 0L, info = res$output)

  f <- manual_section(res, "EX3_FIT", "EX3_STD")
  expect_manual_output_match(f, "Number of obs\\s*=\\s*216")
  expect_manual_num_approx(res, "EX3_LL", -9539.3851, tol = 0.02)
  expect_manual_num_approx(res, "EX3_CHI2", 88.88, tol = 0.05)
  expect_manual_num_approx(res, "EX3_DF", 34, tol = 0)
  expect_manual_num_approx(res, "EX3_P", 0.0000, tol = 1e-4)
  expect_manual_row_approx(f, "^\\s*Affective\\s+", c(0.9758098, 0.0460752, 21.18), tol = 1e-2, occurrence = 2L, label = "a2 Affective")
  expect_manual_row_approx(f, "^\\s*Affective\\s+", c(0.8372599, 0.0355086, 23.58), tol = 1e-2, occurrence = 3L, label = "a3 Affective")
  expect_manual_row_approx(f, "^\\s*Affective\\s+", c(0.9640461, 0.0499203, 19.31), tol = 1e-2, occurrence = 4L, label = "a4 Affective")
  expect_manual_row_approx(f, "^\\s*Affective\\s+", c(1.063701, 0.0435751, 24.41), tol = 1e-2, occurrence = 5L, label = "a5 Affective")
  expect_manual_row_approx(f, "^\\s*Cognitive\\s+", c(1.114702, 0.0655687, 17.00), tol = 1e-2, occurrence = 2L, label = "c2 Cognitive")
  expect_manual_row_approx(f, "^\\s*Cognitive\\s+", c(1.329882, 0.0791968, 16.79), tol = 1e-2, occurrence = 3L, label = "c3 Cognitive")
  expect_manual_row_approx(f, "var\\(e\\.a1\\)", c(384.1359, 43.79119), tol = 0.2, label = "var(e.a1)")
  expect_manual_row_approx(f, "var\\(Affect", c(1644.463, 193.1032), tol = 0.5, label = "var(Affective)")
  expect_manual_row_approx(f, "var\\(Cognit", c(455.9349, 59.11245), tol = 0.2, label = "var(Cognitive)")
  expect_manual_row_approx(f, "Cognitive\\)", c(702.0736, 85.72272, 8.19), tol = 0.3, label = "cov(Affective,Cognitive)")

  st <- manual_section(res, "EX3_STD", "EX3_EQGOF")
  expect_manual_row_approx(st, "^\\s*Affective\\s+", c(0.9003553, 0.0143988), tol = 1e-3, occurrence = 1L, label = "std a1")
  expect_manual_row_approx(st, "^\\s*Affective\\s+", c(0.9521559, 0.0083489), tol = 1e-3, occurrence = 5L, label = "std a5")
  expect_manual_row_approx(st, "^\\s*Cognitive\\s+", c(0.8523351, 0.0212439), tol = 1e-3, occurrence = 1L, label = "std c1")
  expect_manual_row_approx(st, "Cognitive\\)", c(0.8108102, 0.0268853), tol = 1e-3, label = "std cov")

  eg <- manual_section(res, "EX3_EQGOF")
  expect_manual_row_approx(eg, "^\\s*a1\\s+", c(2028.598, 1644.463, 384.1359, 0.8106398, 0.9003553, 0.8106398), tol = 0.5, label = "eqgof a1")
  expect_manual_row_approx(eg, "^\\s*c5\\s+", c(725.3002, 578.4346, 146.8655, 0.7975107, 0.8930346, 0.7975107), tol = 0.5, label = "eqgof c5")
  expect_manual_row_approx(eg, "^\\s*Overall\\s+", 0.9949997, tol = 1e-3, label = "eqgof overall CD")
})
