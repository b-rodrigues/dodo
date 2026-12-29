# Stata 19 Item Response Theory Reference Manual — irt, group()
# https://www.stata.com/manuals/irtirtgroup.pdf
#
# Example 1: Baseline 2-group 2PL model on masc2.dta (group(female))
# Example 2: Nonuniform DIF (ab-DIF) on item q4 + irtgraph icc q4 + lrtest nodif .
# Example 3: Uniform DIF (b-DIF) on item q4 with cns(a@k) + lrtest nodif .

test_that("IRT manual 019 irt, group(): examples 1, 2, and 3 match manual", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "tabulate female",
      "irt 2pl q1-q5, group(female)",
      'display "LL_EX1=" %16.12g e(ll)',
      'display "N_EX1=" %16.12g e(N)',
      'display "NG_EX1=" %16.12g e(N_groups)',
      "estat greport",
      "estimates store nodif",
      'display "EX2_BEGIN"',
      "irt (0: 2pl q4) (1: 2pl q4) (2pl q1 q2 q3 q5), group(female)",
      'display "LL_EX2=" %16.12g e(ll)',
      "estat greport",
      "irtgraph icc q4",
      'graph export "ex2_icc_q4.svg", replace',
      "lrtest nodif .",
      'display "LR2_CHI2=" %16.12g r(chi2)',
      'display "LR2_DF=" %16.12g r(df)',
      'display "LR2_P=" %16.12g r(p)',
      'display "EX3_BEGIN"',
      "irt (0: 2pl q4, cns(a@k)) (1: 2pl q4, cns(a@k)) (2pl q1 q2 q3 q5), group(female)",
      'display "LL_EX3=" %16.12g e(ll)',
      "estat greport",
      "lrtest nodif .",
      'display "LR3_CHI2=" %16.12g r(chi2)',
      'display "LR3_DF=" %16.12g r(df)',
      'display "LR3_P=" %16.12g r(p)'
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: Baseline group 2PL
  expect_manual_num_approx(res, "N_EX1", 1500, tol = 0)
  expect_manual_num_approx(res, "NG_EX1", 2, tol = 0)
  expect_manual_num_approx(res, "LL_EX1", -4476.3447, tol = 2e-3)
  expect_manual_output_match(res, "Group: Male")
  expect_manual_output_match(res, "Group: Female")
  expect_manual_row_approx(res, "^\\s*mean\\(Theta\\)\\s+", c(0, -0.13482217), tol = 3e-3, label = "ex1:mean")
  expect_manual_row_approx(res, "^\\s*var\\(Theta\\)\\s+", c(1, 0.6239155), tol = 5e-3, label = "ex1:var")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(1.1879233, 1.1879233), tol = 3e-3, label = "ex1:q1:a")
  expect_manual_row_approx(res, "^\\s*Diff\\s+", c(-0.55077963, -0.55077963), tol = 3e-3, label = "ex1:q1:b")

  # Example 2: Nonuniform DIF (ab-DIF) on q4
  ex2 <- manual_section(res, "EX2_BEGIN", "EX3_BEGIN")
  expect_manual_num_approx(ex2, "LL_EX2", -4469.5261, tol = 2e-3)
  expect_manual_row_approx(ex2, "^\\s*Discrim\\s+", c(0.6144966, 1.3545995), tol = 5e-3, label = "ex2:q4:a")
  expect_manual_row_approx(ex2, "^\\s*Diff\\s+", c(0.25540185, 0.39356964), tol = 5e-3, label = "ex2:q4:b")
  expect_manual_row_approx(ex2, "^\\s*mean\\(Theta\\)\\s+", c(0, -0.06285455), tol = 3e-3, label = "ex2:mean")
  expect_manual_row_approx(ex2, "^\\s*var\\(Theta\\)\\s+", c(1, 0.50301021), tol = 5e-3, label = "ex2:var")
  expect_manual_num_approx(ex2, "LR2_CHI2", 13.64, tol = 0.03)
  expect_manual_num_approx(ex2, "LR2_DF", 2, tol = 0)
  expect_manual_num_approx(ex2, "LR2_P", 0.0011, tol = 2e-4)
  expect_manual_plot_saved(res, "ex2_icc_q4.svg")

  # Example 3: Uniform DIF (b-DIF) on q4
  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_row_approx(ex3, "^\\s*Discrim\\s+", c(0.78202733, 0.78202733), tol = 4e-3, label = "ex3:q4:a")
  expect_manual_row_approx(ex3, "^\\s*Diff\\s+", c(0.20904803, 0.64854407), tol = 5e-3, label = "ex3:q4:b")
  expect_manual_row_approx(ex3, "^\\s*mean\\(Theta\\)\\s+", c(0, -0.07076921), tol = 3e-3, label = "ex3:mean")
  expect_manual_row_approx(ex3, "^\\s*var\\(Theta\\)\\s+", c(1, 0.62679028), tol = 5e-3, label = "ex3:var")
  expect_manual_num_approx(ex3, "LR3_CHI2", 8.21, tol = 0.03)
  expect_manual_num_approx(ex3, "LR3_DF", 1, tol = 0)
  expect_manual_num_approx(ex3, "LR3_P", 0.0042, tol = 3e-4)
})
