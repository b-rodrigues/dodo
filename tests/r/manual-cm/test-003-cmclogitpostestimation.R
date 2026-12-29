# Stata 19 Choice Models Reference Manual — cmclogit postestimation
# https://www.stata.com/manuals/cmcmclogitpostestimation.pdf

test_that("CM manual 003 cmclogit postestimation: examples 1-3 test, predict, cmtab, cmchoiceset", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      "quietly cmclogit purchase dealers, casevars(i.gender income)",
      'display "EX1_TEST1"',
      "test [Japanese]:1.gender = [Korean]:1.gender",
      'display "T1_CHI2=" %12.6f r(chi2)',
      'display "T1_P=" %12.6f r(p)',
      'display "T1_DF=" r(df)',
      'display "EX1_TEST2"',
      "test [Japanese = European = Korean]:1.gender",
      'display "T2_CHI2=" %12.6f r(chi2)',
      'display "T2_P=" %12.6f r(p)',
      'display "T2_DF=" r(df)',
      'display "EX2_PREDICT"',
      "predict p",
      "format p %6.3f",
      "list consumerid car purchase gender income p if consumerid <= 4, sepby(consumerid) abbr(10)",
      'display "EX3_CMTAB"',
      "cmtab if e(sample), choice(purchase)",
      'display "EX3_CMCHOICESET"',
      "cmchoiceset if e(sample)"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  t1 <- manual_section(res, "EX1_TEST1", "EX1_TEST2")
  expect_manual_num_approx(t1, "T1_CHI2", 1.00, tol = 0.01)
  expect_manual_num_approx(t1, "T1_P", 0.3169, tol = 0.001)
  expect_equal(manual_num(t1, "T1_DF"), 1)

  t2 <- manual_section(res, "EX1_TEST2", "EX2_PREDICT")
  expect_manual_num_approx(t2, "T2_CHI2", 15.62, tol = 0.02)
  expect_manual_num_approx(t2, "T2_P", 0.0004, tol = 0.0005)
  expect_equal(manual_num(t2, "T2_DF"), 2)

  p2 <- manual_section(res, "EX2_PREDICT", "EX3_CMTAB")
  expect_manual_output_match(p2, "\\(option pr assumed; Pr\\(car\\)\\)")
  expect_manual_row_approx(p2, "^\\s*1\\.\\s+1\\s+American\\s+1\\s+Male\\s+", c(46.7, 0.391), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*2\\.\\s+1\\s+Japanese\\s+0\\s+Male\\s+", c(46.7, 0.374), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*3\\.\\s+1\\s+European\\s+0\\s+Male\\s+", c(46.7, 0.183), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*4\\.\\s+1\\s+Korean\\s+0\\s+Male\\s+", c(46.7, 0.053), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*5\\.\\s+2\\s+American\\s+1\\s+Male\\s+", c(26.1, 0.493), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*6\\.\\s+2\\s+Japanese\\s+0\\s+Male\\s+", c(26.1, 0.274), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*7\\.\\s+2\\s+European\\s+0\\s+Male\\s+", c(26.1, 0.095), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*8\\.\\s+2\\s+Korean\\s+0\\s+Male\\s+", c(26.1, 0.138), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*9\\.\\s+3\\s+American\\s+0\\s+Male\\s+", c(32.7, 0.524), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*10\\.\\s+3\\s+Japanese\\s+1\\s+Male\\s+", c(32.7, 0.337), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*11\\.\\s+3\\s+European\\s+0\\s+Male\\s+", c(32.7, 0.138), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*12\\.\\s+4\\s+American\\s+1\\s+Female\\s+", c(49.2, 0.391), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*13\\.\\s+4\\s+Japanese\\s+0\\s+Female\\s+", c(49.2, 0.496), tol = 0.002)
  expect_manual_row_approx(p2, "^\\s*14\\.\\s+4\\s+European\\s+0\\s+Female\\s+", c(49.2, 0.113), tol = 0.002)

  s_tab <- manual_section(res, "EX3_CMTAB", "EX3_CMCHOICESET")
  expect_manual_row_approx(s_tab, "^\\s*American\\s+", c(376, 43.62, 43.62), tol = 0.01)
  expect_manual_row_approx(s_tab, "^\\s*Japanese\\s+", c(316, 36.66, 80.28), tol = 0.01)
  expect_manual_row_approx(s_tab, "^\\s*European\\s+", c(130, 15.08, 95.36), tol = 0.01)
  expect_manual_row_approx(s_tab, "^\\s*Korean\\s+", c(40, 4.64, 100.00), tol = 0.01)
  expect_manual_row_approx(s_tab, "^\\s*Total\\s+", c(862, 100.00), tol = 0.01)

  s_cs <- manual_section(res, "EX3_CMCHOICESET")
  expect_manual_row_approx(s_cs, "^\\s*1 2 3\\s+", c(373, 43.27, 43.27), tol = 0.01)
  expect_manual_row_approx(s_cs, "^\\s*1 2 3 4\\s+", c(489, 56.73, 100.00), tol = 0.01)
  expect_manual_row_approx(s_cs, "^\\s*Total\\s+", c(862, 100.00), tol = 0.01)
})
