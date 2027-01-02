# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xttobit postestimation
# https://www.stata.com/manuals/xtxttobitpostestimation.pdf
#
# Worked examples:
#   Example 1: Average marginal probabilities at specified covariate values (nlswork3)

test_that("xttobit postestimation: manual example 1 centile and average marginal probabilities", {
  res <- run_manual_example(
    c(
      'use "nlswork3.dta", clear',
      "quietly xttobit ln_wage i.union age grade not_smsa south##c.year, ul(1.9)",
      'display "EX1_CENTILE"',
      "centile ln_wage, centile(20)",
      'display "EX1_C_N=" r(N)',
      'display "EX1_C_VAL=" r(c_1)',
      'display "EX1_C_LB=" r(lb_1)',
      'display "EX1_C_UB=" r(ub_1)',
      'display "EX1_MARGINS"',
      "margins, dydx(union) predict(pr(.,1.30)) at(age=30 south=1 year=88 grade=12 union=0) at(age=30 south=1 year=88 grade=16 union=0)",
      'display "EX1_M_N=" r(N)',
      'display "EX1_END"'
    ),
    data = "nlswork3"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_c <- manual_section(res, "EX1_CENTILE", "EX1_MARGINS")
  expect_manual_row_approx(
    sec_c, "^\\s*ln_wage\\s*(?:[|│]\\s*)?",
    c(28534, 20, 1.301507, 1.297063, 1.308635),
    tol = 1e-4
  )
  expect_manual_num_approx(sec_c, "EX1_C_N", 28534, tol = 1e-6)
  expect_manual_num_approx(sec_c, "EX1_C_VAL", 1.301507, tol = 1e-4)
  expect_manual_num_approx(sec_c, "EX1_C_LB", 1.297063, tol = 1e-4)
  expect_manual_num_approx(sec_c, "EX1_C_UB", 1.308635, tol = 1e-4)

  sec_m <- manual_section(res, "EX1_MARGINS", "EX1_END")
  expect_manual_output_match(sec_m, "Average marginal effects")
  expect_manual_row_approx(sec_m, "Number of obs\\s*=\\s*", 19224, tol = 1e-6)
  expect_manual_output_match(sec_m, "Model VCE:\\s*OIM")
  expect_manual_output_match(sec_m, "Expression:\\s*Pr\\(ln_wage<1\\.30\\),\\s*predict\\(pr\\(\\.,1\\.30\\)\\)")
  expect_manual_output_match(sec_m, "dy/dx wrt:\\s*1\\.union")
  expect_manual_output_match(sec_m, "1\\._at:\\s*union\\s*=\\s*0")
  expect_manual_output_match(sec_m, "2\\._at:\\s*union\\s*=\\s*0")
  expect_manual_output_match(sec_m, "0\\.union\\s*\\(base outcome\\)")
  expect_manual_output_match(sec_m, "1\\.union")
  expect_manual_row_approx(
    sec_m, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(-0.0992088, 0.0057424, -17.28, 0.000, -0.1104637, -0.0879539),
    tol = 1e-3, label = "1.union at 1._at"
  )
  expect_manual_row_approx(
    sec_m, "^\\s*2(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(-0.0374347, 0.0033407, -11.21, 0.000, -0.0439823, -0.0308871),
    tol = 1e-3, label = "1.union at 2._at"
  )
  expect_manual_output_match(sec_m, "dy/dx for factor levels is the discrete change from the base level\\.")
  expect_manual_num_approx(sec_m, "EX1_M_N", 19224, tol = 1e-6)
})
