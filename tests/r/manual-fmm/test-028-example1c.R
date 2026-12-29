# Stata 19 Finite Mixture Models Reference Manual — Example 1c
# https://www.stata.com/manuals/fmmexample1c.pdf
#
# Testing coefficients across class models on mus03sub.dta (continuing Ex 1b):
#   fmm, coeflegend
#   test (_b[lmedexp:1.Class#1.sex] = _b[lmedexp:2.Class#1.sex])
#   test (_b[lmedexp:2.Class#1.sex] = _b[lmedexp:3.Class#1.sex])
#   test (_b[lmedexp:1.Class#1.sex] = _b[lmedexp:2.Class#1.sex]) ///
#        (_b[lmedexp:2.Class#1.sex] = _b[lmedexp:3.Class#1.sex])
#   contrast sex#a.Class, equation(lmedexp)

test_that("FMM manual 028 example 1c: coeflegend, test, and contrast across classes", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "quietly fmm 3, lcprob(totchr): regress lmedexp income c.age##c.age totchr i.sex",
      'display "LEG_BEGIN"',
      "fmm, coeflegend",
      'display "LEG_END"',
      'display "T1_BEGIN"',
      "test (_b[lmedexp:1.Class#1.sex] = _b[lmedexp:2.Class#1.sex])",
      'display "T1_END"',
      'display "T2_BEGIN"',
      "test (_b[lmedexp:2.Class#1.sex] = _b[lmedexp:3.Class#1.sex])",
      'display "T2_END"',
      'display "TJ_BEGIN"',
      "test (_b[lmedexp:1.Class#1.sex] = _b[lmedexp:2.Class#1.sex]) (_b[lmedexp:2.Class#1.sex] = _b[lmedexp:3.Class#1.sex])",
      'display "TJ_END"',
      'display "CON_BEGIN"',
      "contrast sex#a.Class, equation(lmedexp)",
      'display "CON_END"',
      'display "CON_P=" %16.12g r(p)'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  leg <- manual_section(res, "LEG_BEGIN", "LEG_END")
  expect_manual_output_match(leg, "_b\\[2\\.Class:totchr\\]")
  expect_manual_output_match(leg, "_b\\[2\\.Class:_cons\\]")
  expect_manual_output_match(leg, "_b\\[3\\.Class:totchr\\]")
  expect_manual_output_match(leg, "_b\\[lmedexp:1\\.Class#c\\.income\\]")
  expect_manual_output_match(leg, "_b\\[lmedexp:1\\.sex#1\\.Class\\]")
  expect_manual_output_match(leg, "_b\\[lmedexp:1\\.Class\\]")
  expect_manual_output_match(leg, "_b\\[/var\\(e\\.lmedexp\\)#1\\.Class\\]")

  t1 <- manual_section(res, "T1_BEGIN", "T1_END")
  expect_manual_row_approx(t1, "chi2\\(\\s*1\\)\\s*=", 3.04, tol = 0.05, label = "test 1 vs 2 chi2")
  expect_manual_row_approx(t1, "Prob > chi2\\s*=", 0.0811, tol = 0.005, label = "test 1 vs 2 p")

  t2 <- manual_section(res, "T2_BEGIN", "T2_END")
  expect_manual_row_approx(t2, "chi2\\(\\s*1\\)\\s*=", 1.46, tol = 0.05, label = "test 2 vs 3 chi2")
  expect_manual_row_approx(t2, "Prob > chi2\\s*=", 0.2270, tol = 0.005, label = "test 2 vs 3 p")

  tj <- manual_section(res, "TJ_BEGIN", "TJ_END")
  expect_manual_row_approx(tj, "chi2\\(\\s*2\\)\\s*=", 5.11, tol = 0.05, label = "joint test chi2")
  expect_manual_row_approx(tj, "Prob > chi2\\s*=", 0.0775, tol = 0.005, label = "joint test p")

  con <- manual_section(res, "CON_BEGIN", "CON_END")
  expect_manual_output_match(con, "Contrasts of marginal linear predictions")
  expect_manual_row_approx(con, "\\(joint\\)\\s+\\(1 vs 2\\)\\s+", c(1, 3.04, 0.0811), tol = 0.05, label = "contrast 1 vs 2")
  expect_manual_row_approx(con, "\\(joint\\)\\s+\\(2 vs 3\\)\\s+", c(1, 1.46, 0.2270), tol = 0.05, label = "contrast 2 vs 3")
  expect_manual_row_approx(con, "^\\s*Joint\\s+", c(2, 5.11, 0.0775), tol = 0.05, label = "contrast joint")
})
