# Stata 19 Finite Mixture Models Reference Manual — Example 1d
# https://www.stata.com/manuals/fmmexample1d.pdf
#
# Component-specific covariates using hybrid syntax on mus03sub.dta:
#   fmm, lcprob(totchr): (regress lmedexp income c.age##c.age totchr) ///
#                        (regress lmedexp income c.age##c.age totchr i.sex) ///
#                        (regress lmedexp income c.age##c.age totchr i.sex)
#   estimates store fmm3ff
#   lcstats fmm3f fmm3ff, aic bic

test_that("FMM manual 029 example 1d: hybrid syntax with component-specific covariates", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "quietly fmm 3, lcprob(totchr): regress lmedexp income c.age##c.age totchr i.sex",
      "estimates store fmm3f",
      'display "FMM3FF_BEGIN"',
      "fmm, lcprob(totchr): (regress lmedexp income c.age##c.age totchr) (regress lmedexp income c.age##c.age totchr i.sex) (regress lmedexp income c.age##c.age totchr i.sex)",
      'display "FMM3FF_END"',
      "estimates store fmm3ff",
      'display "LCS_BEGIN"',
      "lcstats fmm3f fmm3ff, aic bic",
      'display "LCS_END"'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "FMM3FF_BEGIN", "FMM3FF_END")
  expect_manual_output_match(f, "Finite mixture model\\s+Number of obs\\s*=\\s*2,955")
  expect_manual_row_approx(f, "^\\s*Log likelihood\\s*=", -4713.1378, tol = 1e-2)
  expect_manual_row_approx(f, "^\\s*totchr\\s+", c(0.9462362, 0.2230292, 4.24, 0.000, 0.509107, 1.383366), tol = 5e-3, label = "2.Class totchr")
  expect_manual_row_approx(f, "^\\s*_cons\\s+", c(-0.6516843, 0.4582362, -1.42, 0.155, -1.549811, 0.2464422), tol = 5e-3, label = "2.Class _cons")
  expect_manual_row_approx(f, "^\\s*totchr\\s+", c(1.18053, 0.2592234, 4.55, 0.000, 0.6724612, 1.688598), tol = 5e-3, label = "3.Class totchr")
  expect_manual_row_approx(f, "^\\s*_cons\\s+", c(-3.351777, 0.6142948, -5.46, 0.000, -4.555773, -2.147781), tol = 5e-3, label = "3.Class _cons")

  # Class 1 has no sex term; verify var & totchr for all 3 classes
  expect_manual_row_approx(f, "^\\s*totchr\\s+", c(0.5379611, 0.1147846, 4.69, 0.000, 0.3129875, 0.7629347), tol = 5e-3, label = "c1 totchr")
  expect_manual_row_approx(f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(2.326567, 0.2087898, 1.951315, 2.773983), tol = 1e-2, label = "c1 var")
  expect_manual_row_approx(f, "^\\s*Female\\s+", c(-0.1060824, 0.0560499, -1.89, 0.058, -0.2159383, 0.0037734), tol = 5e-3, label = "c2 Female")
  expect_manual_row_approx(f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.7398619, 0.0805511, 0.5976923, 0.9158486), tol = 1e-2, label = "c2 var")
  expect_manual_row_approx(f, "^\\s*Female\\s+", c(-0.2824174, 0.1344932, -2.10, 0.036, -0.5460192, -0.0188156), tol = 5e-3, label = "c3 Female")
  expect_manual_row_approx(f, "^\\s*var\\(e\\.lmed~p\\)\\s+", c(0.3186378, 0.098786, 0.1735412, 0.5850485), tol = 1e-2, label = "c3 var")

  lcs <- manual_section(res, "LCS_BEGIN", "LCS_END")
  expect_manual_row_approx(lcs, "^\\s*fmm3f\\s+", c(3, 2955, -4712.39, 25, 9474.77, 9624.56, 0.5018), tol = 0.1, label = "fmm3f")
  expect_manual_row_approx(lcs, "^\\s*fmm3ff\\s+", c(3, 2955, -4713.14, 24, 9474.28, 9618.07, 0.5006), tol = 0.1, label = "fmm3ff")
})
