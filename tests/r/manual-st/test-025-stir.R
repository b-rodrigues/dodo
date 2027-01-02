# Stata 19 Survival Analysis Reference Manual — stir
# https://www.stata.com/manuals/ststir.pdf
#
# Worked examples:
# - Unstratified incidence-rate comparison with mid-p values (page2.dta)
# - Unstratified incidence-rate comparison with exact p-values and noshow (page2.dta)

test_that("ST manual 025 stir: page2.dta mid-p and exact comparisons match manual", {
  res <- run_manual_example(
    c(
      'use "page2.dta", clear',
      'display "EX1_BEGIN"',
      'stir group',
      'display "EX1_R ird=" r(ird) " lb_ird=" r(lb_ird) " ub_ird=" r(ub_ird) " irr=" r(irr) " lb_irr=" r(lb_irr) " ub_irr=" r(ub_irr)',
      'display "EX1_R2 afe=" r(afe) " lb_afe=" r(lb_afe) " ub_afe=" r(ub_afe) " afp=" r(afp) " plm=" r(p_lower_midp) " pum=" r(p_upper_midp) " ptm=" r(p_twosided_midp)',
      'display "EX2_BEGIN"',
      'stir group, exact noshow',
      'display "EX2_R ple=" r(p_lower_exact) " pue=" r(p_upper_exact) " pte=" r(p_twosided_exact)'
    ),
    data = "page2"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Incidence-rate comparison")
  expect_manual_output_match(ex1, "Exposed:\\s*group\\s*=\\s*2")
  expect_manual_output_match(ex1, "Unexposed:\\s*group\\s*=\\s*1")
  expect_manual_row_approx(ex1, "^\\s*Failures\\s+", c(19, 17, 36), tol = 0, label = "ex1 failures")
  expect_manual_row_approx(ex1, "^\\s*Time\\s+", c(5023, 4095, 9118), tol = 0, label = "ex1 time")
  expect_manual_row_approx(ex1, "^\\s*Incidence rate\\s+", c(0.0037826, 0.0041514, 0.0039482), tol = 1e-6, label = "ex1 rate")
  expect_manual_row_approx(ex1, "Inc\\. rate diff\\.\\s+", c(-0.0003688, -0.002974, 0.0022364), tol = 1e-6, label = "ex1 ird")
  expect_manual_row_approx(ex1, "Inc\\. rate ratio\\s+", c(0.9111616, 0.4484366, 1.866047), tol = 1e-5, label = "ex1 irr")
  expect_manual_row_approx(ex1, "Prev\\. frac\\. ex\\.\\s+", c(0.0888384, -0.8660469, 0.5515634), tol = 1e-5, label = "ex1 pfe")
  expect_manual_row_approx(ex1, "Prev\\. frac\\. pop\\s+", 0.04894, tol = 1e-5, label = "ex1 pfp")
  expect_manual_output_match(ex1, "Mid-p-values for tests of incidence-rate difference:")
  expect_manual_row_approx(ex1, "Adj Pr\\(Exposed failures <= 19\\)\\s*=", 0.3900, tol = 5e-4, label = "ex1 midp lower")
  expect_manual_row_approx(ex1, "Adj Pr\\(Exposed failures >= 19\\)\\s*=", 0.6100, tol = 5e-4, label = "ex1 midp upper")
  expect_manual_row_approx(ex1, "Two-sided p-value\\s*=", 0.7799, tol = 5e-4, label = "ex1 midp two-sided")

  expect_manual_num_approx(ex1, "ird", -0.0003688, tol = 1e-6, label = "r(ird)")
  expect_manual_num_approx(ex1, "lb_ird", -0.002974, tol = 1e-6, label = "r(lb_ird)")
  expect_manual_num_approx(ex1, "ub_ird", 0.0022364, tol = 1e-6, label = "r(ub_ird)")
  expect_manual_num_approx(ex1, "irr", 0.9111616, tol = 1e-5, label = "r(irr)")
  expect_manual_num_approx(ex1, "lb_irr", 0.4484366, tol = 1e-5, label = "r(lb_irr)")
  expect_manual_num_approx(ex1, "ub_irr", 1.866047, tol = 1e-5, label = "r(ub_irr)")
  expect_manual_num_approx(ex1, "afe", 0.0888384, tol = 1e-5, label = "r(afe)")
  expect_manual_num_approx(ex1, "lb_afe", -0.8660469, tol = 1e-5, label = "r(lb_afe)")
  expect_manual_num_approx(ex1, "ub_afe", 0.5515634, tol = 1e-5, label = "r(ub_afe)")
  expect_manual_num_approx(ex1, "afp", 0.04894, tol = 1e-5, label = "r(afp)")
  expect_manual_num_approx(ex1, "plm", 0.3900, tol = 5e-4, label = "r(p_lower_midp)")
  expect_manual_num_approx(ex1, "pum", 0.6100, tol = 5e-4, label = "r(p_upper_midp)")
  expect_manual_num_approx(ex1, "ptm", 0.7799, tol = 5e-4, label = "r(p_twosided_midp)")

  ex2 <- manual_section(res, "EX2_BEGIN")
  expect_manual_output_no_match(ex2, "Failure _d:")
  expect_manual_row_approx(ex2, "^\\s*Failures\\s+", c(19, 17, 36), tol = 0, label = "ex2 failures")
  expect_manual_row_approx(ex2, "^\\s*Time\\s+", c(5023, 4095, 9118), tol = 0, label = "ex2 time")
  expect_manual_row_approx(ex2, "^\\s*Incidence rate\\s+", c(0.0037826, 0.0041514, 0.0039482), tol = 1e-6, label = "ex2 rate")
  expect_manual_row_approx(ex2, "Inc\\. rate diff\\.\\s+", c(-0.0003688, -0.002974, 0.0022364), tol = 1e-6, label = "ex2 ird")
  expect_manual_row_approx(ex2, "Inc\\. rate ratio\\s+", c(0.9111616, 0.4484366, 1.866047), tol = 1e-5, label = "ex2 irr")
  expect_manual_output_match(ex2, "Exact p-values for tests of incidence-rate difference:")
  expect_manual_row_approx(ex2, "Pr\\(Exposed failures <= 19\\)\\s*=", 0.4536, tol = 5e-4, label = "ex2 exact lower")
  expect_manual_row_approx(ex2, "Pr\\(Exposed failures >= 19\\)\\s*=", 0.6737, tol = 5e-4, label = "ex2 exact upper")
  expect_manual_row_approx(ex2, "Two-sided p-value\\s*=", 0.9071, tol = 5e-4, label = "ex2 exact two-sided")

  expect_manual_num_approx(ex2, "ple", 0.4536, tol = 5e-4, label = "r(p_lower_exact)")
  expect_manual_num_approx(ex2, "pue", 0.6737, tol = 5e-4, label = "r(p_upper_exact)")
  expect_manual_num_approx(ex2, "pte", 0.9071, tol = 5e-4, label = "r(p_twosided_exact)")
})
