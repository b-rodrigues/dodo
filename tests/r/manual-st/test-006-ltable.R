# Stata 19 Survival Analysis Reference Manual — ltable
# https://www.stata.com/manuals/stltable.pdf
#
# Worked examples:
# - Example 1: Unit-interval life table for group 1 (rat.dta)
# - Example 2: Aggregated intervals (width, cutoffs, open-ended) (rat.dta)
# - Example 3: Separate tables for each group via by(group) (rat.dta)
# - Example 4: Cumulative failure table via failure (rat.dta)
# - Example 5: Survival table with frequency weights (selvin.dta)
# - Example 6: Hazard table and survival graph with CIs (tumor.dta)

test_that("ST manual 006 ltable: Examples 1-4 rat.dta match manual", {
  res <- run_manual_example(
    c(
      'use "rat.dta", clear',
      'display "EX1_LIST1_BEGIN"',
      'list in 1/5',
      'display "EX1_LIST0_BEGIN"',
      'list if died==0',
      'display "EX1_BEGIN"',
      'ltable t died if group==1',
      'display "EX2A_BEGIN"',
      'ltable t died if group==1, interval(30)',
      'display "EX2B_BEGIN"',
      'ltable t died if group==1, interval(120,180,210,240,330)',
      'display "EX2C_BEGIN"',
      'ltable t died if group==1, interval(120,180,210,240)',
      'display "EX3_BEGIN"',
      'ltable t died, by(group) interval(30)',
      'display "EX4_BEGIN"',
      'ltable t died if group==1, interval(30) failure'
    ),
    data = "rat"
  )

  expect_identical(res$status, 0L, info = res$output)

  l1 <- manual_section(res, "EX1_LIST1_BEGIN", "EX1_LIST0_BEGIN")
  expect_manual_row_approx(l1, "^\\s*1\\.\\s+", c(1, 143, 1), tol = 0, label = "rat row 1")
  expect_manual_row_approx(l1, "^\\s*5\\.\\s+", c(1, 190, 1), tol = 0, label = "rat row 5")

  l0 <- manual_section(res, "EX1_LIST0_BEGIN", "EX1_BEGIN")
  expect_manual_row_approx(l0, "^\\s*18\\.\\s+", c(1, 216, 0), tol = 0, label = "rat cens 18")
  expect_manual_row_approx(l0, "^\\s*19\\.\\s+", c(1, 244, 0), tol = 0, label = "rat cens 19")
  expect_manual_row_approx(l0, "^\\s*39\\.\\s+", c(2, 204, 0), tol = 0, label = "rat cens 39")
  expect_manual_row_approx(l0, "^\\s*40\\.\\s+", c(2, 344, 0), tol = 0, label = "rat cens 40")

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2A_BEGIN")
  expect_manual_row_approx(ex1, "^\\s*143\\s+144\\s+", c(19, 1, 0, 0.9474, 0.0512, 0.6812, 0.9924), tol = 5e-4, label = "ex1 143")
  expect_manual_row_approx(ex1, "^\\s*164\\s+165\\s+", c(18, 1, 0, 0.8947, 0.0704, 0.6408, 0.9726), tol = 5e-4, label = "ex1 164")
  expect_manual_row_approx(ex1, "^\\s*188\\s+189\\s+", c(17, 2, 0, 0.7895, 0.0935, 0.5319, 0.9153), tol = 5e-4, label = "ex1 188")
  expect_manual_row_approx(ex1, "^\\s*190\\s+191\\s+", c(15, 1, 0, 0.7368, 0.1010, 0.4789, 0.8810), tol = 5e-4, label = "ex1 190")
  expect_manual_row_approx(ex1, "^\\s*192\\s+193\\s+", c(14, 1, 0, 0.6842, 0.1066, 0.4279, 0.8439), tol = 5e-4, label = "ex1 192")
  expect_manual_row_approx(ex1, "^\\s*206\\s+207\\s+", c(13, 1, 0, 0.6316, 0.1107, 0.3790, 0.8044), tol = 5e-4, label = "ex1 206")
  expect_manual_row_approx(ex1, "^\\s*209\\s+210\\s+", c(12, 1, 0, 0.5789, 0.1133, 0.3321, 0.7626), tol = 5e-4, label = "ex1 209")
  expect_manual_row_approx(ex1, "^\\s*213\\s+214\\s+", c(11, 1, 0, 0.5263, 0.1145, 0.2872, 0.7188), tol = 5e-4, label = "ex1 213")
  expect_manual_row_approx(ex1, "^\\s*216\\s+217\\s+", c(10, 1, 1, 0.4709, 0.1151, 0.2410, 0.6713), tol = 5e-4, label = "ex1 216")
  expect_manual_row_approx(ex1, "^\\s*220\\s+221\\s+", c(8, 1, 0, 0.4120, 0.1148, 0.1937, 0.6194), tol = 5e-4, label = "ex1 220")
  expect_manual_row_approx(ex1, "^\\s*227\\s+228\\s+", c(7, 1, 0, 0.3532, 0.1125, 0.1502, 0.5648), tol = 5e-4, label = "ex1 227")
  expect_manual_row_approx(ex1, "^\\s*230\\s+231\\s+", c(6, 1, 0, 0.2943, 0.1080, 0.1105, 0.5070), tol = 5e-4, label = "ex1 230")
  expect_manual_row_approx(ex1, "^\\s*234\\s+235\\s+", c(5, 1, 0, 0.2355, 0.1012, 0.0751, 0.4459), tol = 5e-4, label = "ex1 234")
  expect_manual_row_approx(ex1, "^\\s*244\\s+245\\s+", c(4, 0, 1, 0.2355, 0.1012, 0.0751, 0.4459), tol = 5e-4, label = "ex1 244")
  expect_manual_row_approx(ex1, "^\\s*246\\s+247\\s+", c(3, 1, 0, 0.1570, 0.0931, 0.0312, 0.3721), tol = 5e-4, label = "ex1 246")
  expect_manual_row_approx(ex1, "^\\s*265\\s+266\\s+", c(2, 1, 0, 0.0785, 0.0724, 0.0056, 0.2864), tol = 5e-4, label = "ex1 265")
  expect_manual_row_approx(ex1, "^\\s*304\\s+305\\s+", c(1, 1, 0, 0.0000), tol = 5e-4, label = "ex1 304")
  expect_manual_output_match(ex1, "^\\s*304\\s+305\\s+1\\s+1\\s+0\\s+0\\.0000\\s+\\.\\s+\\.\\s+\\.")

  ex2a <- manual_section(res, "EX2A_BEGIN", "EX2B_BEGIN")
  expect_manual_row_approx(ex2a, "^\\s*120\\s+150\\s+", c(19, 1, 0, 0.9474, 0.0512, 0.6812, 0.9924), tol = 5e-4, label = "ex2a 120-150")
  expect_manual_row_approx(ex2a, "^\\s*150\\s+180\\s+", c(18, 1, 0, 0.8947, 0.0704, 0.6408, 0.9726), tol = 5e-4, label = "ex2a 150-180")
  expect_manual_row_approx(ex2a, "^\\s*180\\s+210\\s+", c(17, 6, 0, 0.5789, 0.1133, 0.3321, 0.7626), tol = 5e-4, label = "ex2a 180-210")
  expect_manual_row_approx(ex2a, "^\\s*210\\s+240\\s+", c(11, 6, 1, 0.2481, 0.1009, 0.0847, 0.4552), tol = 5e-4, label = "ex2a 210-240")
  expect_manual_row_approx(ex2a, "^\\s*240\\s+270\\s+", c(4, 2, 1, 0.1063, 0.0786, 0.0139, 0.3090), tol = 5e-4, label = "ex2a 240-270")
  expect_manual_row_approx(ex2a, "^\\s*300\\s+330\\s+", c(1, 1, 0, 0.0000), tol = 5e-4, label = "ex2a 300-330")

  ex2b <- manual_section(res, "EX2B_BEGIN", "EX2C_BEGIN")
  expect_manual_row_approx(ex2b, "^\\s*120\\s+180\\s+", c(19, 2, 0, 0.8947, 0.0704, 0.6408, 0.9726), tol = 5e-4, label = "ex2b 120-180")
  expect_manual_row_approx(ex2b, "^\\s*180\\s+210\\s+", c(17, 6, 0, 0.5789, 0.1133, 0.3321, 0.7626), tol = 5e-4, label = "ex2b 180-210")
  expect_manual_row_approx(ex2b, "^\\s*210\\s+240\\s+", c(11, 6, 1, 0.2481, 0.1009, 0.0847, 0.4552), tol = 5e-4, label = "ex2b 210-240")
  expect_manual_row_approx(ex2b, "^\\s*240\\s+330\\s+", c(4, 3, 1, 0.0354, 0.0486, 0.0006, 0.2245), tol = 5e-4, label = "ex2b 240-330")

  ex2c <- manual_section(res, "EX2C_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(ex2c, "^\\s*120\\s+180\\s+", c(19, 2, 0, 0.8947, 0.0704, 0.6408, 0.9726), tol = 5e-4, label = "ex2c 120-180")
  expect_manual_row_approx(ex2c, "^\\s*180\\s+210\\s+", c(17, 6, 0, 0.5789, 0.1133, 0.3321, 0.7626), tol = 5e-4, label = "ex2c 180-210")
  expect_manual_row_approx(ex2c, "^\\s*210\\s+240\\s+", c(11, 6, 1, 0.2481, 0.1009, 0.0847, 0.4552), tol = 5e-4, label = "ex2c 210-240")
  expect_manual_row_approx(ex2c, "^\\s*240\\s+\\.\\s+", c(4, 3, 1, 0.0354, 0.0486, 0.0006, 0.2245), tol = 5e-4, label = "ex2c 240-.")

  ex3 <- manual_section(res, "EX3_BEGIN", "EX4_BEGIN")
  expect_manual_output_match(ex3, "group\\s*=\\s*1")
  expect_manual_output_match(ex3, "group\\s*=\\s*2")
  expect_manual_row_approx(ex3, "^\\s*120\\s+150\\s+", c(19, 1, 0, 0.9474, 0.0512, 0.6812, 0.9924), tol = 5e-4, occurrence = 1L, label = "ex3 g1 120-150")
  expect_manual_row_approx(ex3, "^\\s*210\\s+240\\s+", c(11, 6, 1, 0.2481, 0.1009, 0.0847, 0.4552), tol = 5e-4, occurrence = 1L, label = "ex3 g1 210-240")
  expect_manual_row_approx(ex3, "^\\s*300\\s+330\\s+", c(1, 1, 0, 0.0000), tol = 5e-4, occurrence = 1L, label = "ex3 g1 300-330")
  expect_manual_row_approx(ex3, "^\\s*120\\s+150\\s+", c(21, 1, 0, 0.9524, 0.0465, 0.7072, 0.9932), tol = 5e-4, occurrence = 2L, label = "ex3 g2 120-150")
  expect_manual_row_approx(ex3, "^\\s*150\\s+180\\s+", c(20, 2, 0, 0.8571, 0.0764, 0.6197, 0.9516), tol = 5e-4, occurrence = 2L, label = "ex3 g2 150-180")
  expect_manual_row_approx(ex3, "^\\s*180\\s+210\\s+", c(18, 2, 1, 0.7592, 0.0939, 0.5146, 0.8920), tol = 5e-4, occurrence = 2L, label = "ex3 g2 180-210")
  expect_manual_row_approx(ex3, "^\\s*210\\s+240\\s+", c(15, 7, 0, 0.4049, 0.1099, 0.1963, 0.6053), tol = 5e-4, occurrence = 2L, label = "ex3 g2 210-240")
  expect_manual_row_approx(ex3, "^\\s*240\\s+270\\s+", c(8, 2, 0, 0.3037, 0.1031, 0.1245, 0.5057), tol = 5e-4, occurrence = 2L, label = "ex3 g2 240-270")
  expect_manual_row_approx(ex3, "^\\s*270\\s+300\\s+", c(6, 4, 0, 0.1012, 0.0678, 0.0172, 0.2749), tol = 5e-4, label = "ex3 g2 270-300")
  expect_manual_row_approx(ex3, "^\\s*300\\s+330\\s+", c(2, 1, 0, 0.0506, 0.0493, 0.0035, 0.2073), tol = 5e-4, occurrence = 2L, label = "ex3 g2 300-330")
  expect_manual_row_approx(ex3, "^\\s*330\\s+360\\s+", c(1, 0, 1, 0.0506, 0.0493, 0.0035, 0.2073), tol = 5e-4, label = "ex3 g2 330-360")

  ex4 <- manual_section(res, "EX4_BEGIN")
  expect_manual_output_match(ex4, "Cum\\.")
  expect_manual_output_match(ex4, "Failure")
  expect_manual_row_approx(ex4, "^\\s*120\\s+150\\s+", c(19, 1, 0, 0.0526, 0.0512, 0.0076, 0.3188), tol = 5e-4, label = "ex4 120-150")
  expect_manual_row_approx(ex4, "^\\s*150\\s+180\\s+", c(18, 1, 0, 0.1053, 0.0704, 0.0274, 0.3592), tol = 5e-4, label = "ex4 150-180")
  expect_manual_row_approx(ex4, "^\\s*180\\s+210\\s+", c(17, 6, 0, 0.4211, 0.1133, 0.2374, 0.6679), tol = 5e-4, label = "ex4 180-210")
  expect_manual_row_approx(ex4, "^\\s*210\\s+240\\s+", c(11, 6, 1, 0.7519, 0.1009, 0.5448, 0.9153), tol = 5e-4, label = "ex4 210-240")
  expect_manual_row_approx(ex4, "^\\s*240\\s+270\\s+", c(4, 2, 1, 0.8937, 0.0786, 0.6910, 0.9861), tol = 5e-4, label = "ex4 240-270")
  expect_manual_row_approx(ex4, "^\\s*300\\s+330\\s+", c(1, 1, 0, 1.0000), tol = 5e-4, label = "ex4 300-330")
})

test_that("ST manual 006 ltable: Example 5 selvin.dta frequency-weighted survival table", {
  res <- run_manual_example(
    c(
      'use "selvin.dta", clear',
      'display "EX5_LIST_BEGIN"',
      'list',
      'display "EX5_BEGIN"',
      'ltable t died [fweight=pop]'
    ),
    data = "selvin"
  )

  expect_identical(res$status, 0L, info = res$output)

  ls <- manual_section(res, "EX5_LIST_BEGIN", "EX5_BEGIN")
  expect_manual_row_approx(ls, "^\\s*1\\.\\s+", c(1946, 0.5, 1, 4), tol = 0, label = "selvin row 1")
  expect_manual_row_approx(ls, "^\\s*2\\.\\s+", c(1946, 0.5, 0, 1), tol = 0, label = "selvin row 2")
  expect_manual_row_approx(ls, "^\\s*3\\.\\s+", c(1946, 5.5, 0, 4), tol = 0, label = "selvin row 3")
  expect_manual_row_approx(ls, "^\\s*4\\.\\s+", c(1947, 0.5, 1, 7), tol = 0, label = "selvin row 4")
  expect_manual_row_approx(ls, "^\\s*5\\.\\s+", c(1947, 2.5, 1, 1), tol = 0, label = "selvin row 5")

  ex5 <- manual_section(res, "EX5_BEGIN")
  expect_manual_row_approx(ex5, "^\\s*0\\s+1\\s+", c(126, 47, 19, 0.5966, 0.0455, 0.5017, 0.6792), tol = 5e-4, label = "ex5 0-1")
  expect_manual_row_approx(ex5, "^\\s*1\\s+2\\s+", c(60, 5, 17, 0.5386, 0.0479, 0.4405, 0.6269), tol = 5e-4, label = "ex5 1-2")
  expect_manual_row_approx(ex5, "^\\s*2\\s+3\\s+", c(38, 2, 15, 0.5033, 0.0508, 0.4002, 0.5977), tol = 5e-4, label = "ex5 2-3")
  expect_manual_row_approx(ex5, "^\\s*3\\s+4\\s+", c(21, 2, 9, 0.4423, 0.0602, 0.3225, 0.5554), tol = 5e-4, label = "ex5 3-4")
  expect_manual_row_approx(ex5, "^\\s*4\\s+5\\s+", c(10, 0, 6, 0.4423, 0.0602, 0.3225, 0.5554), tol = 5e-4, label = "ex5 4-5")
  expect_manual_row_approx(ex5, "^\\s*5\\s+6\\s+", c(4, 0, 4, 0.4423, 0.0602, 0.3225, 0.5554), tol = 5e-4, label = "ex5 5-6")
})

test_that("ST manual 006 ltable: Example 6 tumor.dta hazard table and survival graph", {
  res <- run_manual_example(
    c(
      'use "tumor.dta", clear',
      'display "EX6_LIST_BEGIN"',
      'list in 1/6, separator(0)',
      'display "EX6_BEGIN"',
      'ltable t d [fweight=pop], hazard interval(0(1)9)',
      'display "EX6_G_BEGIN"',
      'ltable t d [fweight=pop], i(0(1)9) graph notable ci xlab(0(2)10)',
      'graph export "ex6_ltable_ci.svg", replace'
    ),
    data = "tumor"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6 <- manual_section(res, "EX6_BEGIN", "EX6_G_BEGIN")
  expect_manual_output_match(ex6, "Hazard")
  expect_manual_row_approx(ex6, "^\\s*0\\s+1\\s+", c(913, 0.3607, 0.0163, 0.4401, 0.0243, 0.3924, 0.4877), tol = 5e-4, label = "ex6 0-1")
  expect_manual_row_approx(ex6, "^\\s*1\\s+2\\s+", c(505, 0.4918, 0.0176, 0.2286, 0.0232, 0.1831, 0.2740), tol = 5e-4, label = "ex6 1-2")
  expect_manual_row_approx(ex6, "^\\s*2\\s+3\\s+", c(335, 0.5671, 0.0182, 0.1599, 0.0238, 0.1133, 0.2064), tol = 5e-4, label = "ex6 2-3")
  expect_manual_row_approx(ex6, "^\\s*3\\s+4\\s+", c(228, 0.6260, 0.0188, 0.1461, 0.0271, 0.0931, 0.1991), tol = 5e-4, label = "ex6 3-4")
  expect_manual_row_approx(ex6, "^\\s*4\\s+5\\s+", c(169, 0.6436, 0.0190, 0.0481, 0.0182, 0.0125, 0.0837), tol = 5e-4, label = "ex6 4-5")
  expect_manual_row_approx(ex6, "^\\s*5\\s+6\\s+", c(122, 0.6746, 0.0200, 0.0909, 0.0303, 0.0316, 0.1502), tol = 5e-4, label = "ex6 5-6")
  expect_manual_row_approx(ex6, "^\\s*6\\s+7\\s+", c(76, 0.6890, 0.0208, 0.0455, 0.0262, 0.0000, 0.0969), tol = 5e-4, label = "ex6 6-7")
  expect_manual_row_approx(ex6, "^\\s*7\\s+8\\s+", c(56, 0.6952, 0.0213, 0.0202, 0.0202, 0.0000, 0.0598), tol = 5e-4, label = "ex6 7-8")
  expect_manual_row_approx(ex6, "^\\s*8\\s+9\\s+", c(43, 0.7187, 0.0235, 0.0800, 0.0462, 0.0000, 0.1705), tol = 5e-4, label = "ex6 8-9")
  expect_manual_row_approx(ex6, "^\\s*9\\s+\\.\\s+", c(32, 1.0000), tol = 5e-4, label = "ex6 9-.")
  expect_manual_output_match(ex6, "^\\s*9\\s+\\.\\s+32\\s+1\\.0000\\s+\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")

  expect_manual_plot_saved(res, "ex6_ltable_ci.svg")
})
