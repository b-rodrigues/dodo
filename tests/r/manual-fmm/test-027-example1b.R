# Stata 19 Finite Mixture Models Reference Manual — Example 1b
# https://www.stata.com/manuals/fmmexample1b.pdf
#
# Covariates for class membership on mus03sub.dta (N = 2,955):
#   fmm 3: regress lmedexp income c.age##c.age totchr i.sex
#   estimates store fmm3
#   fmm 3, lcprob(totchr): regress lmedexp income c.age##c.age totchr i.sex
#   estimates store fmm3f
#   lcstats fmm3 fmm3f, aic bic

test_that("FMM manual 027 example 1b: mus03sub lcprob(totchr) and lcstats comparison", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "fmm 3: regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store fmm3",
      'display "FMM3F_BEGIN"',
      "fmm 3, lcprob(totchr): regress lmedexp income c.age##c.age totchr i.sex",
      'display "FMM3F_END"',
      "estimates store fmm3f",
      'display "LCS_BEGIN"',
      "lcstats fmm3 fmm3f, aic bic",
      'display "LCS_END"'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  f3f <- manual_section(res, "FMM3F_BEGIN", "FMM3F_END")
  expect_manual_output_match(f3f, "Finite mixture model\\s+Number of obs\\s*=\\s*2,955")
  expect_manual_row_approx(f3f, "^\\s*Log likelihood\\s*=", -4712.3871, tol = 1e-2)
  expect_manual_row_approx(f3f, "^\\s*totchr\\s+", c(0.9376084, 0.2222695, 4.22, 0.000, 0.5019683, 1.373249), tol = 5e-3, label = "2.Class totchr")
  expect_manual_row_approx(f3f, "^\\s*_cons\\s+", c(-0.6114399, 0.4542569, -1.35, 0.178, -1.501767, 0.2788872), tol = 5e-3, label = "2.Class _cons")
  expect_manual_row_approx(f3f, "^\\s*totchr\\s+", c(1.16097, 0.2588803, 4.48, 0.000, 0.6535739, 1.668366), tol = 5e-3, label = "3.Class totchr")
  expect_manual_row_approx(f3f, "^\\s*_cons\\s+", c(-3.270603, 0.6134585, -5.33, 0.000, -4.47296, -2.068246), tol = 5e-3, label = "3.Class _cons")

  # Class 1, 2, 3 key coefficients & variances
  expect_manual_row_approx(f3f, "^\\s*totchr\\s+", c(0.5412491, 0.1163553, 4.65, 0.000, 0.3131969, 0.7693012), tol = 5e-3, label = "c1 totchr")
  expect_manual_row_approx(f3f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(2.311098, 0.2100365, 1.934015, 2.761703), tol = 1e-2, label = "c1 var")
  expect_manual_row_approx(f3f, "^\\s*totchr\\s+", c(0.2878736, 0.0354297, 8.13, 0.000, 0.2184327, 0.3573145), tol = 5e-3, label = "c2 totchr")
  expect_manual_row_approx(f3f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.7413402, 0.0801554, 0.5997686, 0.9163288), tol = 1e-2, label = "c2 var")
  expect_manual_row_approx(f3f, "^\\s*Female\\s+", c(-0.3027395, 0.1371042, -2.21, 0.027, -0.5714588, -0.0340202), tol = 5e-3, label = "c3 Female")
  expect_manual_row_approx(f3f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.3241542, 0.1006027, 0.176432, 0.5955603), tol = 1e-2, label = "c3 var")

  lcs <- manual_section(res, "LCS_BEGIN", "LCS_END")
  expect_manual_row_approx(lcs, "^\\s*fmm3\\s+", c(3, 2955, -4727.67, 23, 9501.35, 9639.15, 0.5367), tol = 0.1, label = "lcstats fmm3")
  expect_manual_row_approx(lcs, "^\\s*fmm3f\\s+", c(3, 2955, -4712.39, 25, 9474.77, 9624.56, 0.5018), tol = 0.1, label = "lcstats fmm3f")
})
