# Stata 19 Survival Analysis Reference Manual — sts list
# https://www.stata.com/manuals/ststslist.pdf
#
# Worked examples:
# - Example 1: risktable() and tmax(170) with sts list and sts graph (stan3.dta)
# - Example 2: Nelson-Aalen cumulative hazard with risktable() and compare (stan3.dta)

test_that("ST manual 037 sts list: Examples 1 and 2 stan3.dta match manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset, noshow',
      'display "EX1A_BEGIN"',
      'sts list, by(posttran)',
      'display "EX1B_BEGIN"',
      'sts list, risktable(10 40 to 170) by(posttran)',
      'display "EX1G_BEGIN"',
      'sts graph, risktable(10 40 to 170, failevents lastfailure) by(posttran) xlabel(10 40 to 160 170) tmax(170)',
      'graph export "ex1_risktable_170.svg", replace',
      'display "EX1C_BEGIN"',
      'sts list, risktable(10 40 to 170) by(posttran) tmax(170)',
      'display "EX2A_BEGIN"',
      'sts list, cumhaz risktable(10 40 to 170) by(posttran)',
      'display "EX2B_BEGIN"',
      'sts list, cumhaz risktable(10 40 to 170) by(posttran) compare'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1a <- manual_section(res, "EX1A_BEGIN", "EX1B_BEGIN")
  expect_manual_row_approx(ex1a, "^\\s*1\\s+", c(103, 1, 3, 0.9903, 0.0097, 0.9331, 0.9986), tol = 5e-4, occurrence = 1L, label = "ex1a p0 t=1")
  expect_manual_row_approx(ex1a, "^\\s*2\\s+", c(99, 3, 3, 0.9603, 0.0195, 0.8976, 0.9849), tol = 5e-4, occurrence = 1L, label = "ex1a p0 t=2")
  expect_manual_row_approx(ex1a, "^\\s*3\\s+", c(93, 3, 3, 0.9293, 0.0258, 0.8574, 0.9657), tol = 5e-4, occurrence = 1L, label = "ex1a p0 t=3")
  expect_manual_row_approx(ex1a, "^\\s*1400\\s+", c(1, 0, 1, 0.2359, 0.1217, 0.0545, 0.4882), tol = 5e-4, label = "ex1a p0 t=1400")
  expect_manual_row_approx(ex1a, "^\\s*1\\s+", c(0, 0, -3, 1.0000), tol = 5e-4, occurrence = 2L, label = "ex1a p1 t=1")
  expect_manual_row_approx(ex1a, "^\\s*5\\.1\\s+", c(14, 1, 0, 0.9286, 0.0688, 0.5908, 0.9896), tol = 5e-4, label = "ex1a p1 t=5.1")
  expect_manual_row_approx(ex1a, "^\\s*1799\\s+", c(1, 0, 1, 0.1420, 0.0546, 0.0566, 0.2653), tol = 5e-4, label = "ex1a p1 t=1799")

  ex1b <- manual_section(res, "EX1B_BEGIN", "EX1G_BEGIN")
  expect_manual_row_approx(ex1b, "^\\s*10\\s+", c(74, 9, 34, 0.8724, 0.0346, 0.7858, 0.9256), tol = 5e-4, occurrence = 1L, label = "ex1b p0 10")
  expect_manual_row_approx(ex1b, "^\\s*40\\s+", c(31, 4, 11, 0.6781, 0.0601, 0.5446, 0.7801), tol = 5e-4, occurrence = 1L, label = "ex1b p0 40")
  expect_manual_row_approx(ex1b, "^\\s*70\\s+", c(16, 1, 5, 0.6126, 0.0704, 0.4603, 0.7339), tol = 5e-4, occurrence = 1L, label = "ex1b p0 70")
  expect_manual_row_approx(ex1b, "^\\s*100\\s+", c(10, 1, 0, 0.5616, 0.0810, 0.3900, 0.7022), tol = 5e-4, occurrence = 1L, label = "ex1b p0 100")
  expect_manual_row_approx(ex1b, "^\\s*130\\s+", c(9, 1, 1, 0.5054, 0.0903, 0.3199, 0.6646), tol = 5e-4, occurrence = 1L, label = "ex1b p0 130")
  expect_manual_row_approx(ex1b, "^\\s*160\\s+", c(7, 2, 5, 0.4422, 0.0986, 0.2480, 0.6204), tol = 5e-4, occurrence = 1L, label = "ex1b p0 160")
  expect_manual_row_approx(ex1b, "^\\s*10\\s+", c(16, 6, -31, 0.9286, 0.0688, 0.5908, 0.9896), tol = 5e-4, occurrence = 2L, label = "ex1b p1 10")
  expect_manual_row_approx(ex1b, "^\\s*40\\s+", c(41, 9, -11, 0.7391, 0.0900, 0.5140, 0.8716), tol = 5e-4, occurrence = 2L, label = "ex1b p1 40")
  expect_manual_row_approx(ex1b, "^\\s*70\\s+", c(43, 8, -5, 0.6002, 0.0841, 0.4172, 0.7423), tol = 5e-4, occurrence = 2L, label = "ex1b p1 70")
  expect_manual_row_approx(ex1b, "^\\s*100\\s+", c(40, 2, 1, 0.4814, 0.0762, 0.3271, 0.6198), tol = 5e-4, occurrence = 2L, label = "ex1b p1 100")
  expect_manual_row_approx(ex1b, "^\\s*130\\s+", c(37, 1, 0, 0.4687, 0.0752, 0.3174, 0.6063), tol = 5e-4, occurrence = 2L, label = "ex1b p1 130")
  expect_manual_row_approx(ex1b, "^\\s*160\\s+", c(36, 18, 18, 0.4561, 0.0742, 0.3076, 0.5928), tol = 5e-4, occurrence = 2L, label = "ex1b p1 160")
  expect_manual_output_match(ex1b, "Survival-time summaries shown for specified times in \\(0, 1799\\]\\.")

  ex1c <- manual_section(res, "EX1C_BEGIN", "EX2A_BEGIN")
  expect_manual_row_approx(ex1c, "^\\s*160\\s+", c(7, 0, 1, 0.4422, 0.0986, 0.2480, 0.6204), tol = 5e-4, occurrence = 1L, label = "ex1c p0 160")
  expect_manual_row_approx(ex1c, "^\\s*160\\s+", c(36, 1, -1, 0.4561, 0.0742, 0.3076, 0.5928), tol = 5e-4, occurrence = 2L, label = "ex1c p1 160")
  expect_manual_output_match(ex1c, "Survival-time summaries shown for specified times in \\(0, 170\\]\\.")

  ex2a <- manual_section(res, "EX2A_BEGIN", "EX2B_BEGIN")
  expect_manual_output_match(ex2a, "Nelson-\\s*Aalen cumulative hazard function")
  expect_manual_row_approx(ex2a, "^\\s*10\\s+", c(74, 9, 34, 0.1349, 0.0391, 0.0764, 0.2382), tol = 5e-4, occurrence = 1L, label = "ex2a p0 10")
  expect_manual_row_approx(ex2a, "^\\s*40\\s+", c(31, 4, 11, 0.3824, 0.0871, 0.2448, 0.5976), tol = 5e-4, occurrence = 1L, label = "ex2a p0 40")
  expect_manual_row_approx(ex2a, "^\\s*70\\s+", c(16, 1, 5, 0.4813, 0.1124, 0.3044, 0.7608), tol = 5e-4, occurrence = 1L, label = "ex2a p0 70")
  expect_manual_row_approx(ex2a, "^\\s*100\\s+", c(10, 1, 0, 0.5646, 0.1400, 0.3473, 0.9178), tol = 5e-4, occurrence = 1L, label = "ex2a p0 100")
  expect_manual_row_approx(ex2a, "^\\s*130\\s+", c(9, 1, 1, 0.6646, 0.1720, 0.4002, 1.1037), tol = 5e-4, occurrence = 1L, label = "ex2a p0 130")
  expect_manual_row_approx(ex2a, "^\\s*160\\s+", c(7, 2, 5, 0.7896, 0.2126, 0.4658, 1.3385), tol = 5e-4, occurrence = 1L, label = "ex2a p0 160")
  expect_manual_row_approx(ex2a, "^\\s*10\\s+", c(16, 6, -31, 0.0714, 0.0714, 0.0101, 0.5071), tol = 5e-4, occurrence = 2L, label = "ex2a p1 10")
  expect_manual_row_approx(ex2a, "^\\s*40\\s+", c(41, 9, -11, 0.2929, 0.1176, 0.1334, 0.6433), tol = 5e-4, occurrence = 2L, label = "ex2a p1 40")
  expect_manual_row_approx(ex2a, "^\\s*70\\s+", c(43, 8, -5, 0.4981, 0.1360, 0.2916, 0.8507), tol = 5e-4, occurrence = 2L, label = "ex2a p1 70")
  expect_manual_row_approx(ex2a, "^\\s*100\\s+", c(40, 2, 1, 0.7155, 0.1542, 0.4691, 1.0915), tol = 5e-4, occurrence = 2L, label = "ex2a p1 100")
  expect_manual_row_approx(ex2a, "^\\s*130\\s+", c(37, 1, 0, 0.7418, 0.1564, 0.4908, 1.1214), tol = 5e-4, occurrence = 2L, label = "ex2a p1 130")
  expect_manual_row_approx(ex2a, "^\\s*160\\s+", c(36, 18, 18, 0.7689, 0.1587, 0.5130, 1.1523), tol = 5e-4, occurrence = 2L, label = "ex2a p1 160")

  ex2b <- manual_section(res, "EX2B_BEGIN")
  expect_manual_row_approx(ex2b, "Time\\s+10\\s+", c(0.1349, 0.0714), tol = 5e-4, label = "ex2b 10")
  expect_manual_row_approx(ex2b, "^\\s*40\\s+", c(0.3824, 0.2929), tol = 5e-4, label = "ex2b 40")
  expect_manual_row_approx(ex2b, "^\\s*70\\s+", c(0.4813, 0.4981), tol = 5e-4, label = "ex2b 70")
  expect_manual_row_approx(ex2b, "^\\s*100\\s+", c(0.5646, 0.7155), tol = 5e-4, label = "ex2b 100")
  expect_manual_row_approx(ex2b, "^\\s*130\\s+", c(0.6646, 0.7418), tol = 5e-4, label = "ex2b 130")
  expect_manual_row_approx(ex2b, "^\\s*160\\s+", c(0.7896, 0.7689), tol = 5e-4, label = "ex2b 160")

  expect_manual_plot_saved(res, "ex1_risktable_170.svg")
})
