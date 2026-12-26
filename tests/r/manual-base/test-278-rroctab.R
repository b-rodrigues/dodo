# Stata 19 Base Reference Manual — roctab
# https://www.stata.com/manuals/rroctab.pdf
#
# Example 1 (hanley.dta):
#   list disease rating in 1/9
#   roctab disease rating, table graph summary
#   roctab disease rating, detail
#   roctab disease rating, bamber
#   roctab disease rating, hanley binomial
#
# Example 2 (lorenz.dta):
#   list in 1/7, noobs sep(0)
#   roctab disease class [fweight=pop], graph summary
#   roctab disease class [fweight=pop], lorenz summary graph

test_that("roctab: manual example 1 nonparametric ROC analysis (hanley)", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "list disease rating in 1/9",
      "roctab disease rating, table graph summary",
      'display "R_N=" r(N)',
      'display "R_area=" r(area)',
      'display "R_se=" r(se)',
      'display "R_lb=" r(lb)',
      'display "R_ub=" r(ub)',
      'display "R_level=" r(level)',
      "roctab disease rating, detail",
      "roctab disease rating, bamber",
      'display "RB_se=" r(se)',
      'display "RB_lb=" r(lb)',
      'display "RB_ub=" r(ub)',
      "roctab disease rating, hanley binomial",
      'display "RH_se=" r(se)',
      'display "RH_lb=" r(lb)',
      'display "RH_ub=" r(ub)'
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list disease rating in 1/9
  expect_manual_output_match(res, "1\\.\\s+1\\s+5")
  expect_manual_output_match(res, "2\\.\\s+0\\s+1")
  expect_manual_output_match(res, "4\\.\\s+0\\s+4")
  expect_manual_output_match(res, "6\\.\\s+0\\s+3")
  expect_manual_output_match(res, "8\\.\\s+0\\s+5")
  expect_manual_output_match(res, "9\\.\\s+0\\s+1")

  # roctab disease rating, table graph summary
  expect_manual_output_match(res, "0\\s+33\\s+6\\s+6\\s+11\\s+2\\s+58")
  expect_manual_output_match(res, "1\\s+3\\s+2\\s+2\\s+11\\s+33\\s+51")
  expect_manual_output_match(res, "Total\\s+36\\s+8\\s+8\\s+22\\s+35\\s+109")
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307\\s+0\\.83295\\s+0\\.95339")

  # Stored results r() — default (DeLong)
  expect_equal(manual_num(res, "R_N"), 109)
  expect_equal(manual_num(res, "R_area"), 0.8932, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_se"), 0.0307, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_lb"), 0.83295, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_ub"), 0.95339, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_level"), 95)

  # roctab disease rating, detail
  expect_manual_output_match(res, "\\( >= 1 \\)\\s+100\\.00%\\s+0\\.00%\\s+46\\.79%\\s+1\\.0000")
  expect_manual_output_match(res, "\\( >= 2 \\)\\s+94\\.12%\\s+56\\.90%\\s+74\\.31%\\s+2\\.1835\\s+0\\.1034")
  expect_manual_output_match(res, "\\( >= 3 \\)\\s+90\\.20%\\s+67\\.24%\\s+77\\.98%\\s+2\\.7534\\s+0\\.1458")
  expect_manual_output_match(res, "\\( >= 4 \\)\\s+86\\.27%\\s+77\\.59%\\s+81\\.65%\\s+3\\.8492\\s+0\\.1769")
  expect_manual_output_match(res, "\\( >= 5 \\)\\s+64\\.71%\\s+96\\.55%\\s+81\\.65%\\s+18\\.7647\\s+0\\.3655")
  expect_manual_output_match(res, "\\( > 5 \\)\\s+0\\.00%\\s+100\\.00%\\s+53\\.21%\\s+1\\.0000")

  # roctab disease rating, bamber
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0306\\s+0\\.83317\\s+0\\.95317")
  expect_equal(manual_num(res, "RB_se"), 0.0306, tolerance = 5e-5)
  expect_equal(manual_num(res, "RB_lb"), 0.83317, tolerance = 1e-5)
  expect_equal(manual_num(res, "RB_ub"), 0.95317, tolerance = 1e-5)

  # roctab disease rating, hanley binomial
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0320\\s+0\\.81559\\s+0\\.94180")
  expect_equal(manual_num(res, "RH_se"), 0.0320, tolerance = 5e-5)
  expect_equal(manual_num(res, "RH_lb"), 0.81559, tolerance = 1e-5)
  expect_equal(manual_num(res, "RH_ub"), 0.94180, tolerance = 1e-5)
})

test_that("roctab: manual example 2 frequency weights and lorenz option (lorenz)", {
  res <- run_manual_example(
    c(
      'use "lorenz.dta", clear',
      "list in 1/7, noobs sep(0)",
      "roctab disease class [fweight=pop], graph summary",
      'display "RL_N=" r(N)',
      'display "RL_area=" r(area)',
      'display "RL_se=" r(se)',
      'display "RL_lb=" r(lb)',
      'display "RL_ub=" r(ub)',
      "roctab disease class [fweight=pop], lorenz summary graph",
      'display "RL_pietra=" r(pietra)',
      'display "RL_gini=" r(gini)'
    ),
    data = c("lorenz")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list in 1/7, noobs sep(0)
  expect_manual_output_match(res, "^\\s*0\\s+5\\s+66\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s+11\\s+17\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s+4\\s+16\\s*$")

  # roctab disease class [fweight=pop], graph summary
  expect_manual_output_match(res, "884\\s+0\\.5774\\s+0\\.0215\\s+0\\.53517\\s+0\\.61959")
  expect_equal(manual_num(res, "RL_N"), 884)
  expect_equal(manual_num(res, "RL_area"), 0.5774, tolerance = 5e-5)
  expect_equal(manual_num(res, "RL_se"), 0.0215, tolerance = 5e-5)
  expect_equal(manual_num(res, "RL_lb"), 0.53517, tolerance = 1e-5)
  expect_equal(manual_num(res, "RL_ub"), 0.61959, tolerance = 1e-5)

  # roctab disease class [fweight=pop], lorenz summary graph
  expect_manual_output_match(res, "Pietra index\\s*=\\s*0\\.6493")
  expect_manual_output_match(res, "Gini index\\s*=\\s*0\\.7441")
  expect_equal(manual_num(res, "RL_pietra"), 0.6493, tolerance = 5e-5)
  expect_equal(manual_num(res, "RL_gini"), 0.7441, tolerance = 5e-5)
})
