# Stata 19 Survival Analysis Reference Manual — stintreg
# https://www.stata.com/manuals/ststintreg.pdf
#
# Worked examples:
# - Example 1: Case II interval-censoring — Weibull PH & AFT (cosmesis.dta)
# - Example 2: Comparing distributions — generalized gamma + test /kappa = 1 (cosmesis.dta)
# - Example 3: Case I interval-censoring — exponential PH (lungtumor.dta)
# - Example 4: Modeling ancillary parameters — Weibull nohr & ancillary() (aids.dta)
# - Example 5: Fitting a stratified model — strata() & equivalent ancillary() (aids.dta)

test_that("ST manual 023 stintreg: Examples 1 and 2 cosmesis.dta match manual", {
  res <- run_manual_example(
    c(
      'use "cosmesis.dta", clear',
      'display "EX1_PH_BEGIN"',
      'stintreg i.treat, interval(ltime rtime) distribution(weibull)',
      'display "EX1_AFT_BEGIN"',
      'stintreg i.treat, interval(ltime rtime) distribution(weibull) time',
      'display "EX2_BEGIN"',
      'stintreg i.treat, interval(ltime rtime) distribution(ggamma)',
      'display "TEST_BEGIN"',
      'test /kappa = 1'
    ),
    data = "cosmesis"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: Weibull PH
  ph <- manual_section(res, "EX1_PH_BEGIN", "EX1_AFT_BEGIN")
  expect_manual_output_match(ph, "Weibull PH regression\\s+Number of obs\\s*=\\s*94")
  expect_manual_row_approx(ph, "Uncensored\\s*=", 0, tol = 0, label = "ph unc")
  expect_manual_row_approx(ph, "Left-censored\\s*=", 5, tol = 0, label = "ph lc")
  expect_manual_row_approx(ph, "Right-censored\\s*=", 38, tol = 0, label = "ph rc")
  expect_manual_row_approx(ph, "Interval-cens\\.\\s*=", 51, tol = 0, label = "ph int")
  expect_manual_row_approx(ph, "LR chi2\\(1\\)\\s*=", 10.93, tol = 0.02, label = "ph LR chi2")
  expect_manual_row_approx(ph, "Log likelihood\\s*=", -143.19228, tol = 1e-3, label = "ph ll")
  expect_manual_row_approx(ph, "Prob > chi2\\s*=", 0.0009, tol = 2e-4, label = "ph p")
  expect_manual_row_approx(ph, "^\\s*Radio\\+Chemo\\s+", c(2.498526, 0.7069467, 3.24, 0.001, 1.434961, 4.350383), tol = 1e-3, label = "ph treat HR")
  expect_manual_row_approx(ph, "^\\s*_cons\\s+", c(0.0018503, 0.0013452, -8.66, 0.000, 0.000445, 0.007693), tol = 5e-4, label = "ph _cons")
  expect_manual_row_approx(ph, "/ln_p\\s+", c(0.4785787, 0.1198973, 3.99, 0.000, 0.2435843, 0.713573), tol = 1e-3, label = "ph ln_p")
  expect_manual_row_approx(ph, "^\\s*p\\s+", c(1.613779, 0.1934877, 1.275814, 2.041272), tol = 1e-3, label = "ph p aux")
  expect_manual_row_approx(ph, "^\\s*1/p\\s+", c(0.6196635, 0.074296, 0.4898907, 0.7838134), tol = 1e-3, label = "ph 1/p aux")
  expect_manual_output_match(ph, "Note: _cons estimates baseline hazard\\.")

  # Example 1: Weibull AFT
  aft <- manual_section(res, "EX1_AFT_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(aft, "Weibull AFT regression\\s+Number of obs\\s*=\\s*94")
  expect_manual_row_approx(aft, "Uncensored\\s*=", 0, tol = 0, label = "aft unc")
  expect_manual_row_approx(aft, "Left-censored\\s*=", 5, tol = 0, label = "aft lc")
  expect_manual_row_approx(aft, "Right-censored\\s*=", 38, tol = 0, label = "aft rc")
  expect_manual_row_approx(aft, "Interval-cens\\.\\s*=", 51, tol = 0, label = "aft int")
  expect_manual_row_approx(aft, "LR chi2\\(1\\)\\s*=", 10.93, tol = 0.02, label = "aft LR chi2")
  expect_manual_row_approx(aft, "Log likelihood\\s*=", -143.19228, tol = 1e-3, label = "aft ll")
  expect_manual_row_approx(aft, "Prob > chi2\\s*=", 0.0009, tol = 2e-4, label = "aft p")
  expect_manual_row_approx(aft, "^\\s*Radio\\+Chemo\\s+", c(-0.5674261, 0.175814, -3.23, 0.001, -0.9120151, -0.2228371), tol = 1e-3, label = "aft treat")
  expect_manual_row_approx(aft, "^\\s*_cons\\s+", c(3.899163, 0.1405986, 27.73, 0.000, 3.623595, 4.174731), tol = 1e-3, label = "aft _cons")
  expect_manual_row_approx(aft, "/ln_p\\s+", c(0.4785789, 0.119897, 3.99, 0.000, 0.2435851, 0.7135726), tol = 1e-3, label = "aft ln_p")
  expect_manual_row_approx(aft, "^\\s*p\\s+", c(1.613779, 0.1934873, 1.275815, 2.041271), tol = 1e-3, label = "aft p aux")
  expect_manual_row_approx(aft, "^\\s*1/p\\s+", c(0.6196634, 0.0742958, 0.4898909, 0.7838128), tol = 1e-3, label = "aft 1/p aux")

  # Example 2: Generalized gamma AFT
  gg <- manual_section(res, "EX2_BEGIN", "TEST_BEGIN")
  expect_manual_output_match(gg, "Generalized gamma AFT regression\\s+Number of obs\\s*=\\s*94")
  expect_manual_row_approx(gg, "Uncensored\\s*=", 0, tol = 0, label = "gg unc")
  expect_manual_row_approx(gg, "Left-censored\\s*=", 5, tol = 0, label = "gg lc")
  expect_manual_row_approx(gg, "Right-censored\\s*=", 38, tol = 0, label = "gg rc")
  expect_manual_row_approx(gg, "Interval-cens\\.\\s*=", 51, tol = 0, label = "gg int")
  expect_manual_row_approx(gg, "LR chi2\\(1\\)\\s*=", 11.26, tol = 0.05, label = "gg LR chi2")
  expect_manual_row_approx(gg, "Log likelihood\\s*=", -142.71767, tol = 2e-3, label = "gg ll")
  expect_manual_row_approx(gg, "Prob > chi2\\s*=", 0.0008, tol = 2e-4, label = "gg p")
  expect_manual_row_approx(gg, "^\\s*Radio\\+Chemo\\s+", c(-0.5696387, 0.1686355, -3.38, 0.001, -0.9001581, -0.2391192), tol = 2e-3, label = "gg treat")
  expect_manual_row_approx(gg, "^\\s*_cons\\s+", c(4.009316, 0.1721275, 23.29, 0.000, 3.671952, 4.346679), tol = 2e-3, label = "gg _cons")
  expect_manual_row_approx(gg, "/lnsigma\\s+", c(-0.7016456, 0.2793936, -2.51, 0.012, -1.249247, -0.1540442), tol = 2e-3, label = "gg lnsigma")
  expect_manual_row_approx(gg, "/kappa\\s+", c(1.532208, 0.6176603, 2.48, 0.013, 0.3216163, 2.7428), tol = 3e-3, label = "gg kappa")
  expect_manual_row_approx(gg, "^\\s*sigma\\s+", c(0.4957688, 0.1385146, 0.2867206, 0.8572341), tol = 2e-3, label = "gg sigma")

  tst <- manual_section(res, "TEST_BEGIN")
  expect_manual_row_approx(tst, "chi2\\(\\s*1\\)\\s*=", 0.74, tol = 0.02, label = "kappa test chi2")
  expect_manual_row_approx(tst, "Prob > chi2\\s*=", 0.3889, tol = 1e-3, label = "kappa test p")
})

test_that("ST manual 023 stintreg: Example 3 case I lungtumor.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "lungtumor.dta", clear',
      'display "TAB_BEGIN"',
      'table group status',
      'list in 26/30',
      'generate ltime = death',
      'generate rtime = death',
      'replace ltime = . if status == 1',
      'replace rtime = . if status == 0',
      'list in 26/30',
      'display "EX3_BEGIN"',
      'stintreg i.group, interval(ltime rtime) distribution(exponential)'
    ),
    data = "lungtumor"
  )

  expect_identical(res$status, 0L, info = res$output)

  tb <- manual_section(res, "TAB_BEGIN", "EX3_BEGIN")
  expect_manual_output_match(tb, "CE\\s+69\\s+27\\s+96")
  expect_manual_output_match(tb, "GE\\s+13\\s+35\\s+48")
  expect_manual_output_match(tb, "Total\\s+82\\s+62\\s+144")
  expect_manual_output_match(tb, "\\(62 real changes made, 62 to missing\\)")
  expect_manual_output_match(tb, "\\(82 real changes made, 82 to missing\\)")

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Exponential PH regression\\s+Number of obs\\s*=\\s*144")
  expect_manual_row_approx(ex3, "Uncensored\\s*=", 0, tol = 0, label = "ex3 unc")
  expect_manual_row_approx(ex3, "Left-censored\\s*=", 62, tol = 0, label = "ex3 lc")
  expect_manual_row_approx(ex3, "Right-censored\\s*=", 82, tol = 0, label = "ex3 rc")
  expect_manual_row_approx(ex3, "Interval-cens\\.\\s*=", 0, tol = 0, label = "ex3 int")
  expect_manual_row_approx(ex3, "LR chi2\\(1\\)\\s*=", 16.09, tol = 0.05, label = "ex3 LR chi2")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -81.325875, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.0001, tol = 2e-4, label = "ex3 p")
  expect_manual_row_approx(ex3, "^\\s*GE\\s+", c(2.90202, 0.7728318, 4.00, 0.000, 1.721942, 4.890828), tol = 1e-3, label = "ex3 group GE HR")
  expect_manual_row_approx(ex3, "^\\s*_cons\\s+", c(0.0005664, 0.0001096, -38.63, 0.000, 0.0003876, 0.0008277), tol = 2e-4, label = "ex3 _cons")
  expect_manual_output_match(ex3, "Note: _cons estimates baseline hazard\\.")
})

test_that("ST manual 023 stintreg: Examples 4 and 5 ancillary() and strata() on aids.dta match manual", {
  res <- run_manual_example(
    c(
      'use "aids.dta", clear',
      'display "EX4_BASE_BEGIN"',
      'stintreg i.stage, interval(ltime rtime) distribution(weibull) nohr',
      'display "EX4_ANC_BEGIN"',
      'stintreg i.stage, interval(ltime rtime) distribution(weibull) ancillary(i.dose)',
      'display "EX5_STRATA_BEGIN"',
      'stintreg i.stage, interval(ltime rtime) distribution(weibull) strata(dose)',
      'display "EX5_EQUIV_BEGIN"',
      'stintreg i.stage i.dose, interval(ltime rtime) distribution(weibull) ancillary(i.dose)'
    ),
    data = "aids"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Example 4a: Weibull PH nohr
  b <- manual_section(res, "EX4_BASE_BEGIN", "EX4_ANC_BEGIN")
  expect_manual_output_match(b, "Weibull PH regression\\s+Number of obs\\s*=\\s*31")
  expect_manual_row_approx(b, "Uncensored\\s*=", 0, tol = 0, label = "ex4b unc")
  expect_manual_row_approx(b, "Left-censored\\s*=", 15, tol = 0, label = "ex4b lc")
  expect_manual_row_approx(b, "Right-censored\\s*=", 13, tol = 0, label = "ex4b rc")
  expect_manual_row_approx(b, "Interval-cens\\.\\s*=", 3, tol = 0, label = "ex4b int")
  expect_manual_row_approx(b, "LR chi2\\(1\\)\\s*=", 10.02, tol = 0.05, label = "ex4b LR chi2")
  expect_manual_row_approx(b, "Log likelihood\\s*=", -13.27946, tol = 1e-3, label = "ex4b ll")
  expect_manual_row_approx(b, "Prob > chi2\\s*=", 0.0016, tol = 2e-4, label = "ex4b p")
  expect_manual_row_approx(b, "^\\s*1\\.stage\\s+", c(1.910652, 0.6604416, 2.89, 0.004, 0.6162103, 3.205094), tol = 1e-3, label = "ex4b stage")
  expect_manual_row_approx(b, "^\\s*_cons\\s+", c(-7.952868, 3.000563, -2.65, 0.008, -13.83386, -2.071872), tol = 3e-3, label = "ex4b _cons")
  expect_manual_row_approx(b, "/ln_p\\s+", c(1.036662, 0.397829, 2.61, 0.009, 0.2569319, 1.816393), tol = 1e-3, label = "ex4b ln_p")
  expect_manual_row_approx(b, "^\\s*p\\s+", c(2.81979, 1.121794, 1.292957, 6.149635), tol = 2e-3, label = "ex4b p aux")
  expect_manual_row_approx(b, "^\\s*1/p\\s+", c(0.3546364, 0.1410846, 0.1626113, 0.7734209), tol = 1e-3, label = "ex4b 1/p aux")

  # Example 4b: ancillary(i.dose)
  anc <- manual_section(res, "EX4_ANC_BEGIN", "EX5_STRATA_BEGIN")
  expect_manual_output_match(anc, "note: option nohr is implied if option strata\\(\\) or ancillary\\(\\) is specified\\.")
  expect_manual_row_approx(anc, "LR chi2\\(1\\)\\s*=", 12.20, tol = 0.05, label = "ex4a LR chi2")
  expect_manual_row_approx(anc, "Log likelihood\\s*=", -11.214877, tol = 2e-3, label = "ex4a ll")
  expect_manual_row_approx(anc, "Prob > chi2\\s*=", 0.0005, tol = 2e-4, label = "ex4a p")
  expect_manual_row_approx(anc, "^\\s*1\\.stage\\s+", c(2.795073, 1.1675, 2.39, 0.017, 0.5068147, 5.083331), tol = 3e-3, label = "ex4a stage")
  expect_manual_row_approx(anc, "^\\s*_cons\\s+", c(-10.8462, 4.233062, -2.56, 0.010, -19.14285, -2.549553), tol = 5e-3, occurrence = 1L, label = "ex4a ltime _cons")
  expect_manual_row_approx(anc, "^\\s*1\\.dose\\s+", c(0.1655302, 0.0874501, 1.89, 0.058, -0.0058689, 0.3369292), tol = 2e-3, label = "ex4a ln_p dose")
  expect_manual_row_approx(anc, "^\\s*_cons\\s+", c(1.252361, 0.4143254, 3.02, 0.003, 0.4402978, 2.064424), tol = 2e-3, occurrence = 2L, label = "ex4a ln_p _cons")

  # Example 5: strata(dose) and equivalent ancillary(i.dose) with i.dose in main eq
  for (pair in list(
    list(sec = manual_section(res, "EX5_STRATA_BEGIN", "EX5_EQUIV_BEGIN"), tag = "ex5s"),
    list(sec = manual_section(res, "EX5_EQUIV_BEGIN"), tag = "ex5e")
  )) {
    s <- pair$sec
    tg <- pair$tag
    expect_manual_output_match(s, "note: option nohr is implied if option strata\\(\\) or ancillary\\(\\) is specified\\.")
    expect_manual_row_approx(s, "LR chi2\\(2\\)\\s*=", 12.40, tol = 0.05, label = paste(tg, "LR chi2"))
    expect_manual_row_approx(s, "Log likelihood\\s*=", -11.115197, tol = 2e-3, label = paste(tg, "ll"))
    expect_manual_row_approx(s, "Prob > chi2\\s*=", 0.0020, tol = 2e-4, label = paste(tg, "p"))
    expect_manual_row_approx(s, "^\\s*1\\.stage\\s+", c(2.711532, 1.084146, 2.50, 0.012, 0.5866441, 4.83642), tol = 3e-3, label = paste(tg, "stage"))
    expect_manual_row_approx(s, "^\\s*1\\.dose\\s+", c(-2.661873, 5.883975, -0.45, 0.651, -14.19425, 8.870506), tol = 1e-2, occurrence = 1L, label = paste(tg, "ltime dose"))
    expect_manual_row_approx(s, "^\\s*_cons\\s+", c(-9.143, 4.930796, -1.85, 0.064, -18.80718, 0.5211833), tol = 1e-2, occurrence = 1L, label = paste(tg, "ltime _cons"))
    expect_manual_row_approx(s, "^\\s*1\\.dose\\s+", c(0.4538942, 0.6700991, 0.68, 0.498, -0.8594759, 1.767264), tol = 5e-3, occurrence = 2L, label = paste(tg, "ln_p dose"))
    expect_manual_row_approx(s, "^\\s*_cons\\s+", c(1.051935, 0.6190549, 1.70, 0.089, -0.1613906, 2.26526), tol = 5e-3, occurrence = 2L, label = paste(tg, "ln_p _cons"))
  }
})
