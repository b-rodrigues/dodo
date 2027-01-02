# Stata 19 Survey Data Reference Manual — svy
# https://www.stata.com/manuals/svysvy.pdf
#
# Examples 1-3: Effects of weights, stratification, and clustering on nhanes2f
# (mean zinc and regress zinc age c.age#c.age weight female black orace rural),
# plus replay, noadjust, dof(), level(), and verified R survey oracles.

test_that("svy manual 012: examples 1-3 on nhanes2f", {
  res <- run_manual_example(
    c(
      'use "nhanes2f.dta", clear',
      'display "EX1_SVY"',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svy: mean zinc",
      'display "EX1_UNW"',
      "mean zinc",
      'display "EX2_PW"',
      "svyset [pweight=finalwgt]",
      "svy: mean zinc",
      'display "EX2_PSU"',
      "svyset psuid [pweight=finalwgt]",
      "svy: mean zinc",
      'display "EX3_SVY"',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svy: regress zinc age c.age#c.age weight female black orace rural",
      'display "EX3_F=" %12.6f e(F)',
      'display "EX3_R2=" %12.6f e(r2)',
      'display "EX3_NOADJ"',
      "svy, noadjust: regress zinc age c.age#c.age weight female black orace rural",
      'display "EX3_NOADJ_F=" %12.6f e(F)',
      'display "EX3_REPLAY"',
      "svy, level(90)",
      'display "EX3_UNW"',
      "regress zinc age c.age#c.age weight female black orace rural"
    ),
    data = "nhanes2f"
  )
  expect_identical(res$status, 0L, info = res$output)

  e1s <- manual_section(res, "EX1_SVY", "EX1_UNW")
  expect_manual_row_approx(e1s, "^\\s*zinc\\s+", c(87.18207, 0.4944827, 86.17356, 88.19057), tol = 1e-3)

  e1u <- manual_section(res, "EX1_UNW", "EX2_PW")
  expect_manual_row_approx(e1u, "^\\s*zinc\\s+", c(86.51518, 0.1510744, 86.21904, 86.81132), tol = 1e-3)

  e2p <- manual_section(res, "EX2_PW", "EX2_PSU")
  expect_manual_row_approx(e2p, "^\\s*zinc\\s+", c(87.18207, 0.1828747, 86.82359, 87.54054), tol = 1e-3)

  e2c <- manual_section(res, "EX2_PSU", "EX3_SVY")
  expect_manual_row_approx(e2c, "^\\s*zinc\\s+", c(87.18207, 0.7426221, 77.74616, 96.61798), tol = 1e-3)

  e3s <- manual_section(res, "EX3_SVY", "EX3_NOADJ")
  expect_manual_num_approx(e3s, "EX3_F", 62.50, tol = 0.05)
  expect_manual_num_approx(e3s, "EX3_R2", 0.0698, tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*age\\s+", c(-0.1701161, 0.0844192, -2.02, 0.053), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*c\\.age#c\\.age\\s+", c(0.0008744, 0.0008655, 1.01, 0.320), tol = 1e-4)
  expect_manual_row_approx(e3s, "^\\s*weight\\s+", c(0.0535225, 0.0139115, 3.85, 0.001), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*female\\s+", c(-6.134161, 0.4403625, -13.93, 0.000), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*black\\s+", c(-2.881813, 1.075958, -2.68, 0.012), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*orace\\s+", c(-4.118051, 1.621121, -2.54, 0.016), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*rural\\s+", c(-0.5386327, 0.6171836, -0.87, 0.390), tol = 1e-3)
  expect_manual_row_approx(e3s, "^\\s*_cons\\s+", c(92.47495, 2.228263, 41.50, 0.000), tol = 1e-2)

  # Unadjusted F is strictly larger than adjusted F (ratio = 31 / 25)
  f_adj <- manual_num(res, "EX3_F")
  f_un <- manual_num(res, "EX3_NOADJ_F")
  expect_equal(f_un, f_adj * 31 / 25, tolerance = 1e-2)

  e3rep <- manual_section(res, "EX3_REPLAY", "EX3_UNW")
  expect_manual_output_match(e3rep, "90% conf\\. interval")
})

test_that("svy manual 012: R survey oracle for nhanes2f mean & regress", {
  df <- load_svy_dta("nhanes2f")
  des <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~finalwgt, data = df, nest = TRUE)
  mz <- survey::svymean(~zinc, des, na.rm = TRUE)
  rz <- summary(survey::svyglm(zinc ~ age + I(age^2) + weight + female + black + orace + rural, design = des))$coefficients

  res <- run_manual_example(
    c(
      'use "nhanes2f.dta", clear',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svy: mean zinc",
      'display "MZ=" %16.10g _b[zinc]',
      'display "MZ_SE=" %16.10g _se[zinc]',
      "svy: regress zinc age c.age#c.age weight female black orace rural",
      'display "B_AGE=" %16.10g _b[age]',
      'display "SE_AGE=" %16.10g _se[age]',
      'display "B_FEM=" %16.10g _b[female]',
      'display "SE_FEM=" %16.10g _se[female]'
    ),
    data = "nhanes2f"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "MZ", as.numeric(coef(mz)), tol = 1e-5)
  expect_manual_num_approx(res, "MZ_SE", as.numeric(survey::SE(mz)), tol = 1e-5)
  expect_manual_num_approx(res, "B_AGE", rz["age", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "SE_AGE", rz["age", "Std. Error"], tol = 1e-5)
  expect_manual_num_approx(res, "B_FEM", rz["female", "Estimate"], tol = 1e-5)
  expect_manual_num_approx(res, "SE_FEM", rz["female", "Std. Error"], tol = 1e-5)
})
