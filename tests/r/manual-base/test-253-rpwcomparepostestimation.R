# Stata 19 Base Reference Manual — pwcompare postestimation
# https://www.stata.com/manuals/rpwcomparepostestimation.pdf
#
# Covers every runnable offline example from the manual (dataset: yield.dta):
#   use "yield.dta"
#   regress yield i.fertilizer
#   pwcompare fertilizer, cimargins post
#   nlcom (pct_chg: 100*(_b[2.fertilizer] - _b[1.fertilizer])/_b[1.fertilizer])

test_that("pwcomparepostestimation: manual example output and posted results", {
  res <- run_manual_example(
    c(
      'use "yield.dta"',
      "regress yield i.fertilizer",
      "pwcompare fertilizer, cimargins post",
      'display "ECMD=" e(cmd)',
      'display "EDEPVAR=" e(depvar)',
      'display "EN=" e(N)',
      'display "EDF_R=" e(df_r)',
      'display "EBAL=" e(balanced)',
      "matrix _eb = e(b)",
      'display "EB_ROWS=" rowsof(_eb)',
      'display "EB_COLS=" colsof(_eb)',
      'display "EB_1=" _eb[1,1]',
      'display "EB_2=" _eb[1,2]',
      'display "EB_3=" _eb[1,3]',
      'display "EB_4=" _eb[1,4]',
      'display "EB_5=" _eb[1,5]',
      "matrix _ev = e(V)",
      'display "EV_ROWS=" rowsof(_ev)',
      'display "EV_COLS=" colsof(_ev)',
      'display "EV_11=" _ev[1,1]',
      'display "EV_22=" _ev[2,2]',
      'display "EV_12=" _ev[1,2]',
      'display "RLEVEL=" r(level)',
      'display "RMCTITLE=" r(mctitle_vs)',
      'display "RMCMETHOD=" r(mcmethod_vs)',
      "nlcom (pct_chg: 100*(_b[2.fertilizer] - _b[1.fertilizer])/_b[1.fertilizer])",
      'display "NL_N=" r(N)',
      'display "NL_DF_R=" r(df_r)',
      "matrix _nb = r(b)",
      'display "NL_B=" _nb[1,1]',
      "matrix _nv = r(V)",
      'display "NL_V=" _nv[1,1]',
      "matrix _nt = r(table)",
      'display "NT_ROWS=" rowsof(_nt)',
      'display "NT_COLS=" colsof(_nt)',
      'display "NT_B=" _nt[1,1]',
      'display "NT_SE=" _nt[2,1]',
      'display "NT_Z=" _nt[3,1]',
      'display "NT_P=" _nt[4,1]',
      'display "NT_LL=" _nt[5,1]',
      'display "NT_UL=" _nt[6,1]'
    ),
    data = "yield"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # pwcompare fertilizer, cimargins post — headers & rows
  expect_manual_output_match(res, "^\\s*Pairwise comparisons of marginal linear predictions\\s*$")
  expect_manual_output_match(res, "^\\s*Margins:\\s+asbalanced\\s*$")
  expect_manual_output_match(res, "^\\s*Unadjusted\\s*$")
  expect_manual_output_match(res, "^\\s*Margin\\s+Std\\. err\\.\\s+\\[95% conf\\. interval\\]\\s*$")
  expect_manual_output_match(res, "^\\s*fertilizer\\s*$")
  expect_manual_output_match(res, "10-10-10\\s+41\\.36243\\s+1\\.124298\\s+39\\.14509\\s+43\\.57977")
  expect_manual_output_match(res, "10-08-22\\s+44\\.98515\\s+1\\.124298\\s+42\\.7678\\s+47\\.20249")
  expect_manual_output_match(res, "16-04-08\\s+41\\.85306\\s+1\\.124298\\s+39\\.63571\\s+44\\.0704")
  expect_manual_output_match(res, "18-24-06\\s+46\\.28523\\s+1\\.124298\\s+44\\.06789\\s+48\\.50258")
  expect_manual_output_match(res, "29-03-04\\s+40\\.1241\\s+1\\.124298\\s+37\\.90676\\s+42\\.34145")

  # Posted e() results from pwcompare, post
  expect_identical(manual_tag(res, "ECMD"), "pwcompare")
  expect_identical(manual_tag(res, "EDEPVAR"), "yield")
  expect_equal(manual_num(res, "EN"), 200, tolerance = 0)
  expect_equal(manual_num(res, "EDF_R"), 195, tolerance = 0)
  expect_equal(manual_num(res, "EBAL"), 1, tolerance = 0)
  expect_equal(manual_num(res, "EB_ROWS"), 1, tolerance = 0)
  expect_equal(manual_num(res, "EB_COLS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "EB_1"), 41.36243, tolerance = 5e-6)
  expect_equal(manual_num(res, "EB_2"), 44.98515, tolerance = 5e-6)
  expect_equal(manual_num(res, "EB_3"), 41.85306, tolerance = 5e-6)
  expect_equal(manual_num(res, "EB_4"), 46.28523, tolerance = 5e-6)
  expect_equal(manual_num(res, "EB_5"), 40.1241, tolerance = 5e-6)
  expect_equal(manual_num(res, "EV_ROWS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "EV_COLS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "EV_11"), 1.124298^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "EV_22"), 1.124298^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "EV_12"), 0, tolerance = 1e-10)
  expect_equal(manual_num(res, "RLEVEL"), 95, tolerance = 0)
  expect_identical(manual_tag(res, "RMCTITLE"), "Unadjusted")
  expect_identical(manual_tag(res, "RMCMETHOD"), "noadjust")

  # nlcom — echo line, header, printed row, and r() results
  expect_manual_output_match(res, "pct_chg:\\s+100\\*\\(_b\\[2\\.fertilizer\\] - _b\\[1\\.fertilizer\\]\\)/_b\\[1\\.fertilizer\\]")
  expect_manual_output_match(res, "Coefficient\\s+Std\\. err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95% conf\\. interval\\]")
  expect_manual_output_match(res, "pct_chg\\s+8\\.758479\\s+4\\.015932\\s+2\\.18\\s+0\\.029\\s+\\.8873982\\s+16\\.62956")

  expect_equal(manual_num(res, "NL_N"), 200, tolerance = 0)
  expect_equal(manual_num(res, "NL_DF_R"), 195, tolerance = 0)
  expect_equal(manual_num(res, "NL_B"), 8.758479, tolerance = 5e-6)
  expect_equal(manual_num(res, "NL_V"), 4.015932^2, tolerance = 1e-5)
  expect_equal(manual_num(res, "NT_ROWS"), 9, tolerance = 0)
  expect_equal(manual_num(res, "NT_COLS"), 1, tolerance = 0)
  expect_equal(manual_num(res, "NT_B"), 8.758479, tolerance = 5e-6)
  expect_equal(manual_num(res, "NT_SE"), 4.015932, tolerance = 5e-6)
  expect_equal(manual_num(res, "NT_Z"), 2.18, tolerance = 5e-3)
  expect_equal(manual_num(res, "NT_P"), 0.029, tolerance = 5e-4)
  expect_equal(manual_num(res, "NT_LL"), 0.8873982, tolerance = 5e-7)
  expect_equal(manual_num(res, "NT_UL"), 16.62956, tolerance = 5e-6)
})

test_that("pwcomparepostestimation: R oracle reproduces marginal means and delta-method pct_chg", {
  y <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  m <- lm(yield ~ 0 + factor(fertilizer), data = y)
  b <- unname(coef(m))
  V <- unname(vcov(m))
  se <- sqrt(diag(V))
  tcrit <- qt(0.975, df.residual(m))

  expect_equal(round(b, c(5, 5, 5, 5, 4)), c(41.36243, 44.98515, 41.85306, 46.28523, 40.1241))
  expect_equal(round(se, 6), rep(1.124298, 5))
  expect_equal(round(b - tcrit * se, 5), c(39.14509, 42.76780, 39.63571, 44.06789, 37.90676))
  expect_equal(round(b + tcrit * se, c(5, 5, 4, 5, 5)), c(43.57977, 47.20249, 44.0704, 48.50258, 42.34145))

  pct <- 100 * (b[2] - b[1]) / b[1]
  g <- c(-100 * b[2] / b[1]^2, 100 / b[1], 0, 0, 0)
  se_pct <- as.numeric(sqrt(t(g) %*% V %*% g))
  z_pct <- pct / se_pct
  p_pct <- 2 * pnorm(-abs(z_pct))
  expect_equal(round(pct, 6), 8.758479)
  expect_equal(round(se_pct, 6), 4.015932)
  expect_equal(round(z_pct, 2), 2.18)
  expect_equal(round(p_pct, 3), 0.029)
  expect_equal(round(pct - qnorm(0.975) * se_pct, 7), 0.8873982)
  expect_equal(round(pct + qnorm(0.975) * se_pct, 5), 16.62956)
})
