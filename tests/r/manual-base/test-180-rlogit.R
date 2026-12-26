# Stata 19 Base Reference Manual — logit
# https://www.stata.com/manuals/rlogit.pdf
#
# Covers all examples and technical notes:
#   Ex 1: logit foreign weight mpg (auto.dta)
#   Ex 2: tabulate foreign repair; logit foreign b3.repair (repair.dta — perfect prediction)
#   Tech note 1: drop if foreign==0 & gear_ratio > 3.1; logit foreign mpg weight gear_ratio, nolog
#   Tech note 2: logit y x1 x2 (logitxmpl.dta — nonconvergence & collinearity),
#                egen pattern, logit if pattern != 1, logit y x1, logit y x1 if pattern != 1

test_that("logit: example 1 auto.dta", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "logit foreign weight mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+35\\.72")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-27\\.175156")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.3966")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0039067, 0.0010116, -3.86, 0.000, -0.0058894, -0.001924), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-0.1685869, 0.0919175, -1.83, 0.067, -0.3487418, 0.011568), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(13.70837, 4.518709, 3.03, 0.002, 4.851859, 22.56487), tol = 1e-4)
})

test_that("logit: example 2 perfect prediction on repair.dta", {
  res <- run_manual_example(
    c(
      'use "repair.dta", clear',
      "tabulate foreign repair",
      "logit foreign b3.repair"
    ),
    data = c("repair")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.repair\\s*!=\\s*0\\s*predicts failure perfectly")
  expect_manual_output_match(res, "10 obs not used")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+48")
  expect_manual_output_match(res, "LR\\s+chi2\\(1\\)\\s+=\\s+9\\.53")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0020")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-22\\.229138")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.1765")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-2.197225, 0.7698003, -2.85, 0.004, -3.706005, -0.6884436), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0, 0.4714045, 0, 1.000, -0.9239359, 0.9239359), tol = 1e-4)
})

test_that("logit: completely determined continuous predictors on auto.dta", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "drop if foreign==0 & gear_ratio > 3.1",
      "logit foreign mpg weight gear_ratio, nolog",
      "predict p",
      "sort p",
      "list p in 1/4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+68")
  expect_manual_output_match(res, "LR\\s+chi2\\(3\\)\\s+=\\s+72\\.64")
  # 1-ulp Newton stopping diff vs Stata (-6.4874815 vs -6.4874814)
  expect_manual_row_approx(res, "Log\\s+likelihood\\s+=\\s+", c(-6.4874814), tol = 1e-6)
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.8484")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-0.4944907, 0.2655508, -1.86, 0.063, -1.014961, 0.0259792), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0060919, 0.003101, -1.96, 0.049, -0.0121698, -0.000014), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(15.70509, 8.166234, 1.92, 0.054, -0.300436, 31.71061), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-21.39527, 25.41486, -0.84, 0.400, -71.20747, 28.41694), tol = 1e-4)
  expect_manual_output_match(res, "4 failures and 0 successes completely determined")
})

test_that("logit: collinearity and separation diagnosis on logitxmpl.dta", {
  res <- run_manual_example(
    c(
      'use "logitxmpl.dta", clear',
      "list, separator(0)",
      "capture logit y x1 x2",
      "egen pattern = group(x1 x2)",
      "capture quietly logit y x1 x2, iterate(100)",
      'display "LOGITXMPL_RC=" _rc',
      'display "LOGITXMPL_CONV=" e(converged)',
      'display "LOGITXMPL_NCDF=" e(N_cdf)',
      "predict p",
      "summarize p",
      "tabulate pattern if p < 1e-7",
      "logit y x1 x2 if pattern != 1, nolog",
      "logit y x1, nolog",
      "logit y x1 if pattern != 1, nolog"
    ),
    data = c("logitxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "LOGITXMPL_RC"), 430)
  expect_equal(manual_num(res, "LOGITXMPL_CONV"), 0)
  expect_equal(manual_num(res, "LOGITXMPL_NCDF"), 2)
  expect_manual_output_match(res, "x2 omitted because of collinearity")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-2\\.7725887")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-3\\.6356349")
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(1.098612, 1.825742, 0.60, 0.547, -2.479776, 4.677001), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.098612, 1.154701, -0.95, 0.341, -3.361784, 1.164559), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(0, 2, 0, 1.000, -3.919928, 3.919928), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0, 1.414214, 0, 1.000, -2.771808, 2.771808), tol = 1e-4)
})
