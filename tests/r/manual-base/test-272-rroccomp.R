# Stata 19 Base Reference Manual — roccomp
# https://www.stata.com/manuals/rroccomp.pdf
#
# Example 1 — Correlated data (ct, ct2):
#   use "ct.dta", clear
#   list in 1/7, sep(0)
#   roccomp status mod1 mod2, graph summary
#   use "ct2.dta", clear
#   roccomp status mod1 mod2 mod3, graph summary
#   roccomp status mod1 mod3
#   matrix C=(1,0,-1)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(1,-.5,-.5)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(-1,0,1 \ 0,-1,1)
#   mat list C
#
# Example 2 — Independent data (ct3):
#   use "ct3.dta", clear
#   list in 1/7, sep(0)
#   table (mod status) (rating) [fw=pop], totals(mod mod#status mod#rating)
#   roccomp status rating [fw=pop], by(mod) graph summary
#
# Example 3 — Comparing areas with a gold standard (ct2):
#   use "ct2.dta", clear
#   rocgold status mod1 mod2 mod3, graph summary
#   roccomp status mod1 mod2, graph summary
#   roccomp status mod1 mod3, graph summary

test_that("roccomp: example 1 correlated data (ct, ct2)", {
  res <- run_manual_example(
    c(
      'use "ct.dta", clear',
      "list in 1/7, sep(0)",
      "roccomp status mod1 mod2, graph summary",
      'display "R1_NG=" r(N_g)',
      'display "R1_DF=" r(df)',
      'display "R1_CHI2=" r(chi2)',
      'display "R1_P=" r(p)',
      "matrix list r(V)",
      'use "ct2.dta", clear',
      "roccomp status mod1 mod2 mod3, graph summary",
      'display "R2_NG=" r(N_g)',
      'display "R2_DF=" r(df)',
      'display "R2_CHI2=" r(chi2)',
      'display "R2_P=" r(p)',
      "roccomp status mod1 mod3",
      "matrix C=(1,0,-1)",
      "roccomp status mod1 mod2 mod3, test(C)",
      'display "R3_NG=" r(N_g)',
      'display "R3_DF=" r(df)',
      'display "R3_CHI2=" r(chi2)',
      'display "R3_P=" r(p)',
      "matrix C=(1,-.5,-.5)",
      "roccomp status mod1 mod2 mod3, test(C)",
      'display "R4_NG=" r(N_g)',
      'display "R4_DF=" r(df)',
      'display "R4_CHI2=" r(chi2)',
      'display "R4_P=" r(p)',
      "matrix C=(-1,0,1 \\ 0,-1,1)",
      "mat list C"
    ),
    data = c("ct", "ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list in 1/7, sep(0)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(2, 1, 0), tol = 0, label = "ct row 1")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+", c(5, 5, 1), tol = 0, label = "ct row 2")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+", c(3, 2, 0), tol = 0, label = "ct row 7")

  # roccomp status mod1 mod2, graph summary
  expect_manual_row_approx(
    res, "^\\s*mod1\\s+",
    c(112, 0.8828, 0.0317, 0.82067, 0.94498),
    tol = 1e-4, label = "mod1"
  )
  expect_manual_row_approx(
    res, "^\\s*mod2\\s+",
    c(112, 0.9302, 0.0256, 0.88005, 0.98042),
    tol = 1e-4, label = "mod2"
  )
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*2\\.31\\s+Prob>chi2\\s*=\\s*0\\.1282")
  expect_equal(manual_num(res, "R1_NG"), 2)
  expect_equal(manual_num(res, "R1_DF"), 1)
  expect_equal(manual_num(res, "R1_CHI2"), 2.3146, tolerance = 1e-4)
  expect_equal(manual_num(res, "R1_P"), 0.1282, tolerance = 1e-4)
  expect_manual_row_approx(res, "^\\s*mod1\\s+(?!\\d{2,})", c(0.00100565, 0.00034502), tol = 1e-7, label = "r(V) row 1")
  expect_manual_row_approx(res, "^\\s*mod2\\s+(?!\\d{2,})", c(0.00034502, 0.00065565), tol = 1e-7, label = "r(V) row 2")

  # roccomp status mod1 mod2 mod3, graph summary
  expect_manual_row_approx(
    res, "^\\s*mod3\\s+",
    c(112, 0.9240, 0.0241, 0.87670, 0.97132),
    tol = 1e-4, label = "mod3"
  )
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*6\\.54\\s+Prob>chi2\\s*=\\s*0\\.0381")
  expect_equal(manual_num(res, "R2_NG"), 3)
  expect_equal(manual_num(res, "R2_DF"), 2)
  expect_equal(manual_num(res, "R2_CHI2"), 6.5367, tolerance = 1e-4)
  expect_equal(manual_num(res, "R2_P"), 0.0381, tolerance = 1e-4)

  # roccomp status mod1 mod2 mod3, test(C) with C=(1,0,-1)
  expect_manual_output_match(res, "H0:\\s*Comparison as defined by contrast matrix:\\s*C")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*5\\.25\\s+Prob>chi2\\s*=\\s*0\\.0220")
  expect_equal(manual_num(res, "R3_NG"), 3)
  expect_equal(manual_num(res, "R3_DF"), 1)
  expect_equal(manual_num(res, "R3_CHI2"), 5.2480, tolerance = 1e-4)
  expect_equal(manual_num(res, "R3_P"), 0.0220, tolerance = 1e-4)

  # roccomp status mod1 mod2 mod3, test(C) with C=(1,-.5,-.5)
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*3\\.43\\s+Prob>chi2\\s*=\\s*0\\.0642")
  expect_equal(manual_num(res, "R4_NG"), 3)
  expect_equal(manual_num(res, "R4_DF"), 1)
  expect_equal(manual_num(res, "R4_CHI2"), 3.4252, tolerance = 1e-4)
  expect_equal(manual_num(res, "R4_P"), 0.0642, tolerance = 1e-4)

  # matrix C=(-1,0,1 \ 0,-1,1) / mat list C
  expect_manual_output_match(res, "r1\\s+-1\\s+0\\s+1")
  expect_manual_output_match(res, "r2\\s+0\\s+-1\\s+1")
})

test_that("roccomp: example 2 independent data with frequency weights (ct3)", {
  res <- run_manual_example(
    c(
      'use "ct3.dta", clear',
      "list in 1/7, sep(0)",
      "table (mod status) (rating) [fw=pop], totals(mod mod#status mod#rating)",
      "roccomp status rating [fw=pop], by(mod) graph summary",
      'display "R5_NG=" r(N_g)',
      'display "R5_DF=" r(df)',
      'display "R5_CHI2=" r(chi2)',
      'display "R5_P=" r(p)'
    ),
    data = c("ct3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list in 1/7, sep(0)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(12, 0, 1, 1), tol = 0, label = "ct3 row 1")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+", c(3, 1, 2, 1), tol = 0, label = "ct3 row 7")

  # table (mod status) (rating) [fw=pop], totals(mod mod#status mod#rating)
  expect_manual_output_match(res, "0\\s+12\\s+28\\s+8\\s+6\\s+4\\s+58")
  expect_manual_output_match(res, "1\\s+1\\s+3\\s+6\\s+13\\s+22\\s+9\\s+54")
  expect_manual_output_match(res, "Total\\s+13\\s+31\\s+14\\s+19\\s+26\\s+9\\s+112")
  expect_manual_output_match(res, "Total\\s+34\\s+21\\s+10\\s+22\\s+15\\s+10\\s+112")

  # roccomp status rating [fw=pop], by(mod) graph summary
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(112, 0.8828, 0.0317, 0.82067, 0.94498),
    tol = 1e-4, label = "by mod 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\s+",
    c(112, 0.9302, 0.0256, 0.88005, 0.98042),
    tol = 1e-4, label = "by mod 2"
  )
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*1\\.35\\s+Prob>chi2\\s*=\\s*0\\.2447")
  expect_equal(manual_num(res, "R5_NG"), 2)
  expect_equal(manual_num(res, "R5_DF"), 1)
  expect_equal(manual_num(res, "R5_CHI2"), 1.35, tolerance = 1e-2)
  expect_equal(manual_num(res, "R5_P"), 0.2447, tolerance = 1e-4)
})

test_that("roccomp: example 3 gold standard comparison (rocgold on ct2)", {
  res <- run_manual_example(
    c(
      'use "ct2.dta", clear',
      "rocgold status mod1 mod2 mod3, graph summary",
      'display "RG_NG=" r(N_g)',
      "matrix list r(V)",
      "matrix list r(chi2)",
      "matrix list r(df)",
      "matrix list r(p)",
      "matrix list r(p_adj)",
      "roccomp status mod1 mod2, graph summary",
      "roccomp status mod1 mod3, graph summary"
    ),
    data = c("ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mod1 \\(standard\\)\\s+0\\.8828\\s+0\\.0317")
  expect_manual_row_approx(
    res, "^\\s*mod2\\s+",
    c(0.9302, 0.0256, 2.3146, 1, 0.1282, 0.2563),
    tol = 1e-4, label = "rocgold mod2"
  )
  expect_manual_row_approx(
    res, "^\\s*mod3\\s+",
    c(0.9240, 0.0241, 5.2480, 1, 0.0220, 0.0439),
    tol = 1e-4, label = "rocgold mod3"
  )
  expect_equal(manual_num(res, "RG_NG"), 3)
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*2\\.31\\s+Prob>chi2\\s*=\\s*0\\.1282")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*5\\.25\\s+Prob>chi2\\s*=\\s*0\\.0220")
})
