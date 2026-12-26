# Stata 19 Base Reference Manual — poisson
# https://www.stata.com/manuals/rpoisson.pdf
#
# Covers both examples and the technical note:
#   Ex 1: poisson injuries XYZowned, exposure(n) irr (airline.dta)
#   Tech note: generate lnN=ln(n); poisson injuries XYZowned lnN
#   Ex 2: poisson deaths smokes i.agecat, exposure(pyears) irr (dollhill3.dta)

test_that("poisson: example 1 airline IRR and technical note lnN model", {
  res <- run_manual_example(
    c(
      'use "airline.dta", clear',
      "list",
      "poisson injuries XYZowned, exposure(n) irr",
      "generate lnN=ln(n)",
      "poisson injuries XYZowned lnN"
    ),
    data = c("airline")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+9")
  expect_manual_output_match(res, "LR\\s+chi2\\(1\\)\\s+=\\s+1\\.77")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.1836")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-23\\.027177")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0370")
  expect_manual_row_approx(res, "^\\s*XYZowned\\s+", c(1.463467, 0.406872, 1.37, 0.171, 0.8486578, 2.523675), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(58.04416, 8.558145, 27.54, 0.000, 43.47662, 77.49281), tol = 1e-4)

  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+19\\.15")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0001")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-22\\.332276")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.3001")
  expect_manual_row_approx(res, "^\\s*XYZowned\\s+", c(0.6840667, 0.3895877, 1.76, 0.079, -0.0795111, 1.447645), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*lnN\\s+", c(1.424169, 0.3725155, 3.82, 0.000, 0.6940517, 2.154285), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(4.863891, 0.7090501, 6.86, 0.000, 3.474178, 6.253603), tol = 1e-5)
})

test_that("poisson: example 2 Doll and Hill coronary deaths", {
  res <- run_manual_example(
    c(
      'use "dollhill3.dta", clear',
      "list",
      "poisson deaths smokes i.agecat, exposure(pyears) irr"
    ),
    data = c("dollhill3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
  expect_manual_output_match(res, "LR\\s+chi2\\(5\\)\\s+=\\s+922\\.93")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-33\\.600153")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.9321")
  expect_manual_row_approx(res, "^\\s*smokes\\s+", c(1.425519, 0.1530638, 3.30, 0.001, 1.154984, 1.759421), tol = 1e-4)
  expect_manual_row_approx(res, "45[-–]\\s*54\\s+", c(4.410584, 0.8605197, 7.61, 0.000, 3.009011, 6.464997), tol = 1e-4)
  expect_manual_row_approx(res, "55[-–]\\s*64\\s+", c(13.8392, 2.542638, 14.30, 0.000, 9.654328, 19.83809), tol = 1e-4)
  expect_manual_row_approx(res, "65[-–]\\s*74\\s+", c(28.51678, 5.269878, 18.13, 0.000, 19.85177, 40.96395), tol = 1e-4)
  expect_manual_row_approx(res, "75[-–]\\s*84\\s+", c(40.45121, 7.775511, 19.25, 0.000, 27.75326, 58.95885), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.0003636, 0.0000697, -41.30, 0.000, 0.0002497, 0.0005296), tol = 1e-5)
})
