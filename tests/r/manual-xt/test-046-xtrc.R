# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtrc
# https://www.stata.com/manuals/xtxtrc.pdf
#
# Worked examples:
#   Example 1: Reshape wide + sureg across 5 firms, then Swamy random-coefficients xtrc (invest2)

test_that("xtrc: manual example 1 reshape wide and sureg comparison", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      'display "EX1_RESHAPE"',
      "reshape wide invest market stock, i(time) j(company)",
      'display "EX1_SUREG"',
      "sureg (invest1 market1 stock1) (invest2 market2 stock2) (invest3 market3 stock3) (invest4 market4 stock4) (invest5 market5 stock5)",
      'display "EX1_END"'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_rs <- manual_section(res, "EX1_RESHAPE", "EX1_SUREG")
  expect_manual_output_match(sec_rs, "\\(j = 1 2 3 4 5\\)")
  expect_manual_output_match(sec_rs, "Long\\s*->\\s*Wide")
  expect_manual_row_approx(sec_rs, "Number of observations\\s+", c(100, 20), tol = 1e-6)
  expect_manual_row_approx(sec_rs, "Number of variables\\s+", c(5, 16), tol = 1e-6)
  expect_manual_output_match(sec_rs, "j variable \\(5 values\\)\\s+company\\s*->\\s*\\(dropped\\)")

  sec <- manual_section(res, "EX1_SUREG", "EX1_END")
  expect_manual_output_match(sec, "Seemingly unrelated regression")
  expect_manual_row_approx(
    sec, "^\\s*invest1\\s*(?:[|│]\\s*)?(?=\\d)",
    c(20, 2, 84.94729, 0.9207, 261.32, 0.0000),
    tol = 1e-2, label = "sureg eq1 summary"
  )
  expect_manual_row_approx(
    sec, "^\\s*invest2\\s*(?:[|│]\\s*)?(?=\\d)",
    c(20, 2, 12.36322, 0.9119, 207.21, 0.0000),
    tol = 1e-2, label = "sureg eq2 summary"
  )
  expect_manual_row_approx(
    sec, "^\\s*invest3\\s*(?:[|│]\\s*)?(?=\\d)",
    c(20, 2, 26.46612, 0.6876, 46.88, 0.0000),
    tol = 1e-2, label = "sureg eq3 summary"
  )
  expect_manual_row_approx(
    sec, "^\\s*invest4\\s*(?:[|│]\\s*)?(?=\\d)",
    c(20, 2, 9.742303, 0.7264, 59.15, 0.0000),
    tol = 1e-2, label = "sureg eq4 summary"
  )
  expect_manual_row_approx(
    sec, "^\\s*invest5\\s*(?:[|│]\\s*)?(?=\\d)",
    c(20, 2, 95.85484, 0.4220, 14.97, 0.0006),
    tol = 1e-2, label = "sureg eq5 summary"
  )

  expect_manual_row_approx(
    sec, "^\\s*market1\\s*(?:[|│]\\s*)?",
    c(0.120493, 0.0216291, 5.57, 0.000, 0.0781007, 0.1628853),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock1\\s*(?:[|│]\\s*)?",
    c(0.3827462, 0.032768, 11.68, 0.000, 0.318522, 0.4469703),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-162.3641, 89.45922, -1.81, 0.070, -337.7009, 12.97279),
    tol = 1e-3, occurrence = 1, label = "invest1 _cons"
  )

  expect_manual_row_approx(
    sec, "^\\s*market2\\s*(?:[|│]\\s*)?",
    c(0.0695456, 0.0168975, 4.12, 0.000, 0.0364271, 0.1026641),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock2\\s*(?:[|│]\\s*)?",
    c(0.3085445, 0.0258635, 11.93, 0.000, 0.2578529, 0.3592362),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.5043112, 11.51283, 0.04, 0.965, -22.06042, 23.06904),
    tol = 1e-3, occurrence = 2, label = "invest2 _cons"
  )

  expect_manual_row_approx(
    sec, "^\\s*market3\\s*(?:[|│]\\s*)?",
    c(0.0372914, 0.0122631, 3.04, 0.002, 0.0132561, 0.0613268),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock3\\s*(?:[|│]\\s*)?",
    c(0.130783, 0.0220497, 5.93, 0.000, 0.0875663, 0.1739997),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-22.43892, 25.51859, -0.88, 0.379, -72.45443, 27.57659),
    tol = 1e-3, occurrence = 3, label = "invest3 _cons"
  )

  expect_manual_row_approx(
    sec, "^\\s*market4\\s*(?:[|│]\\s*)?",
    c(0.0570091, 0.0113623, 5.02, 0.000, 0.0347395, 0.0792788),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock4\\s*(?:[|│]\\s*)?",
    c(0.0415065, 0.0412016, 1.01, 0.314, -0.0392472, 0.1222602),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(1.088878, 6.258805, 0.17, 0.862, -11.17815, 13.35591),
    tol = 1e-3, occurrence = 4, label = "invest4 _cons"
  )

  expect_manual_row_approx(
    sec, "^\\s*market5\\s*(?:[|│]\\s*)?",
    c(0.1014782, 0.0547837, 1.85, 0.064, -0.0058958, 0.2088523),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock5\\s*(?:[|│]\\s*)?",
    c(0.3999914, 0.1277946, 3.13, 0.002, 0.1495186, 0.6504642),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(85.42324, 111.8774, 0.76, 0.445, -133.8525, 304.6989),
    tol = 1e-3, occurrence = 5, label = "invest5 _cons"
  )
})

test_that("xtrc: manual example 1 Swamy random-coefficients model", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      'display "EX1_XTRC"',
      "xtrc invest market stock",
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_CHI2C=" e(chi2_c)',
      'display "EX1_DFC=" e(df_chi2c)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_TVAR=" e(tvar)',
      'display "EX1_CHI2TYPE=" e(chi2type)',
      'display "EX1_END"'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX1_XTRC", "EX1_END")
  expect_manual_output_match(sec, "Random-coefficients regression")
  expect_manual_output_match(sec, "Group variable:\\s*company")
  expect_manual_output_match(sec, "Time variable:\\s*time")
  expect_manual_row_approx(sec, "Number of obs\\s*=\\s*", 100, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of groups\\s*=\\s*", 5, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmin\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bavg\\s*=\\s*", 20.0, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmax\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec, "Wald chi2\\(2\\)\\s*=\\s*", 17.55, tol = 1e-2)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0002, tol = 1e-4)
  expect_manual_row_approx(
    sec, "^\\s*market\\s*(?:[|│]\\s*)?",
    c(0.0807646, 0.0250829, 3.22, 0.001, 0.0316031, 0.1299261),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*stock\\s*(?:[|│]\\s*)?",
    c(0.2839885, 0.0677899, 4.19, 0.000, 0.1511229, 0.4168542),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-23.58361, 34.55547, -0.68, 0.495, -91.31108, 44.14386),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "Test of parameter constancy:\\s*chi2\\(12\\)\\s*=\\s*",
    c(603.99, 0.0000),
    tol = 1e-2
  )

  expect_manual_num_approx(sec, "EX1_N", 100, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NG", 5, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_DFM", 2, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_CHI2", 17.55, tol = 1e-2)
  expect_manual_num_approx(sec, "EX1_CHI2C", 603.99, tol = 1e-2)
  expect_manual_num_approx(sec, "EX1_DFC", 12, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GMIN", 20, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GAVG", 20, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GMAX", 20, tol = 1e-6)
  expect_identical(manual_tag(sec, "EX1_CMD"), "xtrc")
  expect_identical(manual_tag(sec, "EX1_IVAR"), "company")
  expect_identical(manual_tag(sec, "EX1_TVAR"), "time")
  expect_identical(manual_tag(sec, "EX1_CHI2TYPE"), "Wald")
})
