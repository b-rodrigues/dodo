# Stata 19 Finite Mixture Models Reference Manual — Example 1a
# https://www.stata.com/manuals/fmmexample1a.pdf
#
# Mixture of linear regression models on mus03sub.dta (N = 2,955):
#   histogram lmedexp, bins(100) normal
#   fmm 3: regress lmedexp income c.age##c.age totchr i.sex
#   estat lcprob, nose
#   estat lcmean
#   estimates store fmm3
#   fmm 2: regress ... / estimates store fmm2
#   fmm 1: regress ... / estimates store fmm1
#   lcstats fmm1 fmm2 fmm3
#   lcstats fmm1 fmm2 fmm3, allic split

test_that("FMM manual 026 example 1a: mus03sub 3-class linear mixture and lcstats", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "histogram lmedexp, bins(100) normal",
      'graph export "ex1a_hist.svg", replace',
      'display "FMM3_BEGIN"',
      "fmm 3: regress lmedexp income c.age##c.age totchr i.sex",
      'display "FMM3_END"',
      'display "LCPROB_BEGIN"',
      "estat lcprob, nose",
      'display "LCPROB_END"',
      'display "LCMEAN_BEGIN"',
      "estat lcmean",
      'display "LCMEAN_END"',
      "estimates store fmm3",
      "fmm 2: regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store fmm2",
      "fmm 1: regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store fmm1",
      'display "LCS1_BEGIN"',
      "lcstats fmm1 fmm2 fmm3",
      'display "LCS1_END"',
      'display "LCS2_BEGIN"',
      "lcstats fmm1 fmm2 fmm3, allic split",
      'display "LCS2_END"',
      'display "S_ROWS=" %16.12g rowsof(r(S))',
      'display "S_COLS=" %16.12g colsof(r(S))'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex1a_hist.svg")

  f3 <- manual_section(res, "FMM3_BEGIN", "FMM3_END")
  expect_manual_output_match(f3, "Finite mixture model\\s+Number of obs\\s*=\\s*2,955")
  expect_manual_row_approx(f3, "^\\s*Log likelihood\\s*=", -4727.6738, tol = 1e-2)
  expect_manual_row_approx(f3, "^\\s*_cons\\s+", c(1.162296, 0.292186, 3.98, 0.000, 0.5896216, 1.73497), tol = 1e-2, label = "2.Class _cons")
  expect_manual_row_approx(f3, "^\\s*_cons\\s+", c(-1.153202, 0.3188697, -3.62, 0.000, -1.778175, -0.5282289), tol = 1e-2, label = "3.Class _cons")

  # Class 1 regression table
  expect_manual_row_approx(f3, "^\\s*income\\s+", c(0.0059804, 0.002604, 2.30, 0.022, 0.0008768, 0.0110841), tol = 1e-3, label = "c1 income")
  expect_manual_row_approx(f3, "^\\s*totchr\\s+", c(0.9223744, 0.0810612, 11.38, 0.000, 0.7634974, 1.081251), tol = 2e-3, label = "c1 totchr")
  expect_manual_row_approx(f3, "^\\s*Female\\s+", c(0.0576508, 0.1453985, 0.40, 0.692, -0.227325, 0.3426266), tol = 2e-3, label = "c1 Female")
  expect_manual_row_approx(f3, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(1.43183, 0.1533984, 1.160642, 1.766382), tol = 5e-3, label = "c1 var")

  # Class 2 regression table
  expect_manual_row_approx(f3, "^\\s*income\\s+", c(0.0023725, 0.0012209, 1.94, 0.052, -0.0000205, 0.0047655), tol = 1e-3, label = "c2 income")
  expect_manual_row_approx(f3, "^\\s*totchr\\s+", c(0.3106586, 0.0292864, 10.61, 0.000, 0.2532583, 0.3680589), tol = 2e-3, label = "c2 totchr")
  expect_manual_row_approx(f3, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.7966127, 0.0805009, 0.6534764, 0.9711013), tol = 5e-3, label = "c2 var")

  # Class 3 regression table
  expect_manual_row_approx(f3, "^\\s*totchr\\s+", c(0.186475, 0.0647115, 2.88, 0.004, 0.0596427, 0.3133072), tol = 2e-3, label = "c3 totchr")
  expect_manual_row_approx(f3, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.3846891, 0.0983236, 0.2331038, 0.634849), tol = 5e-3, label = "c3 var")

  # estat lcprob, nose
  lp <- manual_section(res, "LCPROB_BEGIN", "LCPROB_END")
  expect_manual_row_approx(lp, "^\\s*1\\s+", 0.2215875, tol = 2e-3, label = "lcprob 1")
  expect_manual_row_approx(lp, "^\\s*2\\s+", 0.708474, tol = 2e-3, label = "lcprob 2")
  expect_manual_row_approx(lp, "^\\s*3\\s+", 0.0699385, tol = 2e-3, label = "lcprob 3")

  # estat lcmean
  lm <- manual_section(res, "LCMEAN_BEGIN", "LCMEAN_END")
  expect_manual_output_match(lm, "Latent class marginal means\\s+Number of obs\\s*=\\s*2,955")
  expect_manual_row_approx(lm, "^\\s*lmedexp\\s+", c(7.185846, 0.1572402, 45.70, 0.000, 6.877661, 7.494031), tol = 5e-3, label = "lcmean 1")
  expect_manual_row_approx(lm, "^\\s*lmedexp\\s+", c(8.143981, 0.0469051, 173.63, 0.000, 8.052049, 8.235914), tol = 5e-3, label = "lcmean 2")
  expect_manual_row_approx(lm, "^\\s*lmedexp\\s+", c(10.15809, 0.1712913, 59.30, 0.000, 9.822369, 10.49382), tol = c(5e-3, 5e-3, 0.015, 5e-3, 5e-3, 5e-3), label = "lcmean 3")

  # lcstats fmm1 fmm2 fmm3
  lcs1 <- manual_section(res, "LCS1_BEGIN", "LCS1_END")
  expect_manual_output_match(lcs1, "Latent class statistics")
  expect_manual_row_approx(lcs1, "^\\s*fmm1\\s+", c(1, 2955, -4807.39, 7), tol = 0.05, label = "lcstats fmm1")
  expect_manual_row_approx(lcs1, "^\\s*fmm2\\s+", c(2, 2955, -4758.18, 15, 0.5304, 8, 96.90), tol = 0.05, label = "lcstats fmm2")
  expect_manual_row_approx(lcs1, "^\\s*fmm3\\s+", c(3, 2955, -4727.67, 23, 0.5367, 8, 60.07), tol = 0.05, label = "lcstats fmm3")
  expect_manual_output_match(lcs1, "fmm2.*<0\\.001")
  expect_manual_output_match(lcs1, "fmm3.*<0\\.001")
  expect_manual_output_match(lcs1, "Lo-\\s*Mendell-\\s*Rubin-adjusted likelihood-ratio test statistic")

  # lcstats fmm1 fmm2 fmm3, allic split
  lcs2 <- manual_section(res, "LCS2_BEGIN", "LCS2_END")
  expect_manual_row_approx(lcs2, "^\\s*fmm1\\s+", c(2955, 7, 9628.77, 9670.71, 9628.81, 9677.71), tol = 0.1, label = "split1 fmm1")
  expect_manual_row_approx(lcs2, "^\\s*fmm2\\s+", c(2955, 15, 9546.35, 9636.22, 9546.52, 9651.22, 0.5304), tol = 0.1, label = "split1 fmm2")
  expect_manual_row_approx(lcs2, "^\\s*fmm3\\s+", c(2955, 23, 9501.35, 9639.15, 9501.72, 9662.15, 0.5367), tol = 0.1, label = "split1 fmm3")
  expect_manual_row_approx(lcs2, "^\\s*fmm2\\s+", c(2, -4758.18, 8, 96.90), tol = 0.1, label = "split2 fmm2")
  expect_manual_row_approx(lcs2, "^\\s*fmm3\\s+", c(3, -4727.67, 8, 60.07), tol = 0.1, label = "split2 fmm3")
  expect_equal(manual_num(res, "S_ROWS"), 3)
  expect_equal(manual_num(res, "S_COLS"), 14)
})
