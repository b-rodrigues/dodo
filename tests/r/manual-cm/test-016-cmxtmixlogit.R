# Stata 19 Choice Models Reference Manual — cmxtmixlogit
# https://www.stata.com/manuals/cmcmxtmixlogit.pdf

test_that("CM manual 016 cmxtmixlogit: examples 1-5 panel mixed logit, margins, marginsplot, dydx", {
  res <- run_manual_example(
    c(
      'use "transport.dta", clear',
      "list in 1/12, sepby(t)",
      "cmset id t alt",
      'display "EX1_FIT"',
      "cmxtmixlogit choice trcost, random(trtime) casevars(age income)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_N_PANEL=" e(N_panel)',
      'display "E_INTPTS=" e(intpoints)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "EX2_M1"',
      "margins, at(income=(3 8))",
      'display "EX2_M2"',
      "margins, at(income=(3 8)) subpop(if t==1)",
      'display "EX3_CONTRAST"',
      "margins, at(income=(3 8)) contrast(at(r) nowald) over(t)",
      "marginsplot",
      'graph export "xtmix_plot.svg", replace',
      'display "EX4_ALT"',
      "margins, alternative(Car) at(trcost = generate(trcost)) at(trcost = generate(1.25*trcost)) subpop(if t==1)",
      'display "EX5_DYDX"',
      "margins, dydx(trtime) alternative(Car)"
    ),
    data = "transport"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_FIT", "EX2_M1")
  expect_manual_output_match(s1, "Mixed logit choice model")
  expect_manual_output_match(s1, "Number of obs\\s*=\\s*6,000")
  expect_manual_output_match(s1, "Number of cases\\s*=\\s*1,500")
  expect_manual_output_match(s1, "Panel variable:\\s+id\\s+Number of panels\\s*=\\s*500")
  expect_manual_output_match(s1, "Integration sequence:\\s+Hammersley")
  expect_manual_output_match(s1, "Integration points:\\s+594")
  expect_manual_output_match(s1, "Wald chi2\\(8\\)\\s*=\\s*432\\.6")
  expect_manual_output_match(s1, "Log simulated-likelihood\\s*=\\s*-1005\\.9")
  expect_manual_row_approx(s1, "^\\s*trcost\\s+", c(-0.8388216, 0.0438587), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*trtime\\s+", c(-1.508756, 0.2641554), tol = 0.03)
  expect_manual_row_approx(s1, "^\\s*sd\\(trtime\\)\\s+", c(1.945596, 0.2594145), tol = 0.03)
  expect_manual_output_match(s1, "Car\\s+\\(base alternative\\)")
  expect_manual_row_approx(s1, "^\\s*age\\s+", c(0.1538915, 0.0672638), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*income\\s+", c(-0.3815444, 0.0347459), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*income\\s+", c(-0.5225054, 0.0463235), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*income\\s+", c(-0.9016697, 0.0686042), tol = 0.02)
  expect_equal(manual_tag(s1, "E_CMD"), "cmxtmixlogit")
  expect_equal(manual_num(s1, "E_N"), 6000)
  expect_equal(manual_num(s1, "E_N_CASE"), 1500)
  expect_equal(manual_num(s1, "E_N_PANEL"), 500)
  expect_equal(manual_num(s1, "E_INTPTS"), 594)
  expect_manual_num_approx(s1, "E_LL", -1005.9899, tol = 0.5)

  m1 <- manual_section(res, "EX2_M1", "EX2_M2")
  expect_manual_row_approx(m1, "^\\s*Car#1\\s+", c(0.3331611, 0.0196734), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Car#2\\s+", c(0.7009364, 0.0109829), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Public#1\\s+", c(0.2210964, 0.0184285), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Public#2\\s+", c(0.1801593, 0.0091811), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Bicycle#1\\s+", c(0.1676081, 0.0181511), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Bicycle#2\\s+", c(0.0862692, 0.0080813), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Walk#1\\s+", c(0.2781343, 0.0243791), tol = 0.005)
  expect_manual_row_approx(m1, "^\\s*Walk#2\\s+", c(0.0326352, 0.0058942), tol = 0.005)

  m2 <- manual_section(res, "EX2_M2", "EX3_CONTRAST")
  expect_manual_output_match(m2, "Subpop\\. no\\. obs\\s*=\\s*2,000")
  expect_manual_row_approx(m2, "^\\s*Car#1\\s+", c(0.3280809, 0.0193673), tol = 0.005)
  expect_manual_row_approx(m2, "^\\s*Car#2\\s+", c(0.6910464, 0.0110758), tol = 0.005)

  m3 <- manual_section(res, "EX3_CONTRAST", "EX4_ALT")
  expect_manual_row_approx(m3, "\\(2 vs 1\\)\\s+Car#1\\s+", c(0.3629654, 0.0192268), tol = 0.005)
  expect_manual_row_approx(m3, "\\(2 vs 1\\)\\s+Car#2\\s+", c(0.3734991, 0.0197989), tol = 0.005)
  expect_manual_row_approx(m3, "\\(2 vs 1\\)\\s+Car#3\\s+", c(0.3668613, 0.0191453), tol = 0.005)
  expect_manual_row_approx(m3, "\\(2 vs 1\\)\\s+Walk#3\\s+", c(-0.2528274, 0.0259127), tol = 0.005)
  expect_manual_plot_saved(res, "xtmix_plot.svg")

  m4 <- manual_section(res, "EX4_ALT", "EX5_DYDX")
  expect_manual_row_approx(m4, "^\\s*Car#1\\s+", c(0.5439062, 0.0113994), tol = 0.005)
  expect_manual_row_approx(m4, "^\\s*Car#2\\s+", c(0.4405694, 0.0101017), tol = 0.005)
  expect_manual_row_approx(m4, "^\\s*Public#1\\s+", c(0.2010082, 0.0104382), tol = 0.005)
  expect_manual_row_approx(m4, "^\\s*Public#2\\s+", c(0.2548516, 0.0117988), tol = 0.005)

  m5 <- manual_section(res, "EX5_DYDX")
  expect_manual_output_match(m5, "Average marginal effects")
  expect_manual_row_approx(m5, "^\\s*Car\\s+", c(-0.1581844, 0.0269102, -5.88, 0.000), tol = 0.008)
  expect_manual_row_approx(m5, "^\\s*Public\\s+", c(0.1055447, 0.0171745, 6.15, 0.000), tol = 0.008)
  expect_manual_row_approx(m5, "^\\s*Bicycle\\s+", c(0.0374872, 0.0073318, 5.11, 0.000), tol = 0.005)
  expect_manual_row_approx(m5, "^\\s*Walk\\s+", c(0.0151526, 0.0043034, 3.52, 0.000), tol = 0.005)
})
