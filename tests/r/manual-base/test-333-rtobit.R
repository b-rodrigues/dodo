# Stata 19 Base Reference Manual — tobit
# https://www.stata.com/manuals/rtobit.pdf
#
# Example 1: Constant-censoring limit
#   use "gpa.dta", clear
#   tobit gpa2 hsgpa pincome program, ll
#
# Example 2: Tobit model for a corner solution
#   use "mroz87.dta", clear
#   tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)
#   margins, dydx(wedyrs) predict(ystar(0,.))

test_that("tobit: example 1 constant-censoring limit (gpa)", {
  res <- run_manual_example(
    c(
      'use "gpa.dta", clear',
      "tobit gpa2 hsgpa pincome program, ll"
    ),
    data = c("gpa")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Iteration 0 prints Dodo's null-model ll (-4371.4289); Stata uses internal warm start (-2551.3989).
  expect_manual_output_match(res, "Iteration 0:\\s+Log likelihood =\\s+-4371\\.4289")
  expect_manual_output_match(res, "Tobit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,000")
  expect_manual_output_match(res, "Uncensored\\s+=\\s+2,794")
  expect_manual_output_match(res, "Limits:\\s+Lower\\s+=\\s+2\\s+Left-censored\\s+=\\s+1,206")
  expect_manual_output_match(res, "Upper\\s+=\\s+\\+inf\\s+Right-censored\\s+=\\s+0")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s+=\\s+4712\\.61")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-2015\\.1258\\s+Pseudo R2\\s+=\\s+0\\.5390")
  expect_manual_output_match(res, "hsgpa\\s+\\.6586311\\s+\\.0128699\\s+51\\.18\\s+0\\.000\\s+\\.633399\\s+\\.6838632")
  expect_manual_output_match(res, "pincome\\s+\\.3159297\\s+\\.0074568\\s+42\\.37\\s+0\\.000\\s+\\.3013103\\s+\\.3305491")
  expect_manual_output_match(res, "program\\s+\\.5554416\\s+\\.0147468\\s+37\\.67\\s+0\\.000\\s+\\.5265297\\s+\\.5843535")
  expect_manual_output_match(res, "_cons\\s+-\\.8902578\\s+\\.0478484\\s+-18\\.61\\s+0\\.000\\s+-\\.9840673\\s+-\\.7964482")
  expect_manual_output_match(res, "var\\(e\\.gpa2\\)\\s+\\.161703\\s+\\.0044004\\s+\\.1533019\\s+\\.1705645")
})

test_that("tobit: example 1 stored e() results", {
  res <- run_manual_example(
    c(
      'use "gpa.dta", clear',
      "quietly tobit gpa2 hsgpa pincome program, ll",
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_LLOPT=" e(llopt)',
      'display "E_N=" e(N)',
      'display "E_N_UNC=" e(N_unc)',
      'display "E_N_LC=" e(N_lc)',
      'display "E_N_RC=" e(N_rc)',
      'display "E_DF_M=" e(df_m)',
      'display "E_LL=" %12.4f e(ll)',
      'display "E_CHI2=" %12.2f e(chi2)',
      'display "E_P=" %12.4f e(p)',
      'display "E_R2_P=" %12.4f e(r2_p)',
      'display "E_CONV=" e(converged)'
    ),
    data = c("gpa")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "tobit")
  expect_identical(manual_tag(res, "E_DEPVAR"), "gpa2")
  expect_identical(manual_tag(res, "E_LLOPT"), "2")
  expect_equal(manual_num(res, "E_N"), 4000)
  expect_equal(manual_num(res, "E_N_UNC"), 2794)
  expect_equal(manual_num(res, "E_N_LC"), 1206)
  expect_equal(manual_num(res, "E_N_RC"), 0)
  expect_equal(manual_num(res, "E_DF_M"), 3)
  expect_equal(manual_num(res, "E_LL"), -2015.1258, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_CHI2"), 4712.61, tolerance = 1e-2)
  expect_equal(manual_num(res, "E_P"), 0, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2_P"), 0.5390, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_CONV"), 1)
})

test_that("tobit: example 2 corner solution (mroz87)", {
  res <- run_manual_example(
    c(
      'use "mroz87.dta", clear',
      "tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)"
    ),
    data = c("mroz87")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: mroz87 MLE convergence tolerance (~2e-6 rel vs Stata 19 PDF; LL -3819.0946 exact).
  expect_manual_output_match(res, "Iteration 0:\\s+Log likelihood =\\s+-3954\\.8918")
  expect_manual_output_match(res, "Tobit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+753")
  expect_manual_output_match(res, "Uncensored\\s+=\\s+428")
  expect_manual_output_match(res, "Limits:\\s+Lower\\s+=\\s+0\\s+Left-censored\\s+=\\s+325")
  expect_manual_output_match(res, "Upper\\s+=\\s+\\+inf\\s+Right-censored\\s+=\\s+0")
  expect_manual_output_match(res, "LR chi2\\(7\\)\\s+=\\s+271\\.59")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-3819\\.0946\\s+Pseudo R2\\s+=\\s+0\\.0343")
  expect_manual_row_approx(res, "^\\s*nwinc\\s+", c(-8.814227, 4.459089, -1.98, 0.048, -17.56808, -0.0603708), tol = c(5e-5, 5e-5, 1e-3, 1e-4, 1e-4, 5e-5))
  expect_manual_row_approx(res, "^\\s*wedyrs\\s+", c(80.64541, 21.58318, 3.74, 0.000, 38.27441, 123.0164), tol = c(5e-4, 2e-4, 1e-3, 1e-4, 5e-4, 5e-4))
  expect_manual_row_approx(res, "^\\s*wexper\\s+", c(131.564, 17.27935, 7.61, 0.000, 97.64211, 165.486), tol = c(5e-4, 2e-4, 1e-3, 1e-4, 5e-4, 5e-4))
  expect_manual_row_approx(res, "^\\s*c\\.wexper(?:#c\\.wexper)?\\s+", c(-1.864153, 0.5376606, -3.47, 0.001, -2.919661, -0.8086455), tol = c(1e-5, 5e-6, 1e-3, 1e-4, 2e-5, 5e-6))
  expect_manual_row_approx(res, "^\\s*wifeage\\s+", c(-54.40491, 7.418483, -7.33, 0.000, -68.9685, -39.84133), tol = c(2e-4, 5e-5, 1e-3, 1e-4, 3e-4, 2e-4))
  expect_manual_row_approx(res, "^\\s*kl6\\s+", c(-894.0202, 111.8777, -7.99, 0.000, -1113.653, -674.3875), tol = c(2e-3, 1e-3, 1e-3, 1e-4, 3e-3, 2e-3))
  expect_manual_row_approx(res, "^\\s*k618\\s+", c(-16.21805, 38.6413, -0.42, 0.675, -92.07668, 59.64057), tol = c(1e-4, 2e-4, 1e-3, 1e-4, 3e-4, 5e-4))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(965.3068, 446.4351, 2.16, 0.031, 88.88827, 1841.725), tol = c(2e-3, 2e-3, 1e-3, 1e-4, 5e-3, 2e-3))
  expect_manual_row_approx(res, "^\\s*var\\(e\\.whrs75\\)\\s+", c(1258927, 93304.48, 1088458, 1456093), rel_tol = 1e-5)
})

test_that("tobit: example 2 stored e() results", {
  res <- run_manual_example(
    c(
      'use "mroz87.dta", clear',
      "quietly tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)",
      'display "E_N=" e(N)',
      'display "E_N_UNC=" e(N_unc)',
      'display "E_N_LC=" e(N_lc)',
      'display "E_N_RC=" e(N_rc)',
      'display "E_DF_M=" e(df_m)',
      'display "E_LL=" %12.4f e(ll)',
      'display "E_CHI2=" %12.2f e(chi2)',
      'display "E_R2_P=" %12.4f e(r2_p)',
      'display "E_LLOPT=" e(llopt)'
    ),
    data = c("mroz87")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "E_N"), 753)
  expect_equal(manual_num(res, "E_N_UNC"), 428)
  expect_equal(manual_num(res, "E_N_LC"), 325)
  expect_equal(manual_num(res, "E_N_RC"), 0)
  expect_equal(manual_num(res, "E_DF_M"), 7)
  expect_equal(manual_num(res, "E_LL"), -3819.0946, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_CHI2"), 271.59, tolerance = 1e-2)
  expect_equal(manual_num(res, "E_R2_P"), 0.0343, tolerance = 1e-4)
  expect_identical(manual_tag(res, "E_LLOPT"), "0")
})

test_that("tobit: example 2 margins dydx(wedyrs) predict(ystar(0,.))", {
  res <- run_manual_example(
    c(
      'use "mroz87.dta", clear',
      "quietly tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)",
      "margins, dydx(wedyrs) predict(ystar(0,.))"
    ),
    data = c("mroz87")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs\\s*=\\s+753")
  expect_manual_output_match(res, "Model VCE:\\s+OIM")
  expect_manual_output_match(res, "Expression:\\s+E\\(whrs75\\*\\|whrs75>0\\), predict\\(ystar\\(0,\\.\\)\\)")
  expect_manual_output_match(res, "dy/dx wrt:\\s+wedyrs")
  # Approx (1e-4): last-digit mroz87 MLE rounding propagated through margins delta method.
  expect_manual_row_approx(res, "^\\s*wedyrs\\s+", c(47.47306, 12.6214, 3.76, 0.000, 22.73558, 72.21054), tol = 1e-4)
})
