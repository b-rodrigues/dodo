# Stata 19 Survey Data Reference Manual — Subpopulation estimation
# https://www.stata.com/manuals/svysubpopulationestimation.pdf
#
# Examples 1-3: subpop(female) on nhanes2d, over(race) / over(race marital) /
# subpop(nonblack) over(marital age20) on nmihs, dofsubpop on multiple births,
# plus verified R survey oracles.

test_that("subpopulationestimation manual 011: examples 1-3 subpop, over, omitted strata, dofsubpop", {
  res <- run_manual_example(
    c(
      'display "EX1"',
      'use "nhanes2d.dta", clear',
      "svy, subpop(female): mean heartatk",
      'display "EX1_N=" e(N)',
      'display "EX1_SUBN=" e(N_sub)',
      'display "EX1_SUBPOP=" %16.2f e(N_subpop)',
      'display "EX1_DF=" e(df_r)',
      'display "EX2A"',
      'use "nmihs.dta", clear',
      "svy: mean birthwgt, over(race)",
      'display "EX2B"',
      "svy: mean birthwgt, over(race marital)",
      'display "EX2C"',
      "generate nonblack = (race == 0) if !missing(race)",
      "svy, subpop(nonblack): mean birthwgt, over(marital age20)",
      'display "EX2C_NSTR=" e(N_strata)',
      'display "EX2C_OMIT=" e(N_strata_omit)',
      'display "EX3_DEF"',
      "svy, subpop(multiple): mean birthwgt, over(marital age20)",
      'display "EX3_DEF_DF=" e(df_r)',
      "tabulate marital age20 if multiple",
      "svydescribe if marital == 0 & age20 == 1 & multiple == 1",
      'display "EX3_DS"',
      "svy, subpop(multiple) dofsubpop: mean birthwgt, over(marital age20)",
      'display "EX3_DS_DF=" e(df_r)'
    ),
    data = c("nhanes2d", "nmihs")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2A")
  expect_manual_num_approx(e1, "EX1_N", 10349, tol = 0)
  expect_manual_num_approx(e1, "EX1_SUBN", 5434, tol = 0)
  expect_manual_num_approx(e1, "EX1_SUBPOP", 60971631, tol = 5)
  expect_manual_num_approx(e1, "EX1_DF", 31, tol = 0)
  expect_manual_row_approx(e1, "^\\s*heartatk\\s+", c(0.0193276, 0.0017021, 0.0158562, 0.0227991), tol = 1e-4)

  e2a <- manual_section(res, "EX2A", "EX2B")
  expect_manual_row_approx(e2a, "^\\s*nonblack\\s+", c(3402.32, 7.609532), tol = 1e-2)
  expect_manual_row_approx(e2a, "^\\s*black\\s+", c(3127.834, 6.529814), tol = 1e-2)

  e2b <- manual_section(res, "EX2B", "EX2C")
  expect_manual_row_approx(e2b, "^\\s*nonblack#single\\s+", c(3291.045, 20.18795), tol = 1e-2)
  expect_manual_row_approx(e2b, "^\\s*nonblack#married\\s+", c(3426.407, 8.379497), tol = 1e-2)
  expect_manual_row_approx(e2b, "^\\s*black#single\\s+", c(3073.122, 8.752553), tol = 1e-2)
  expect_manual_row_approx(e2b, "^\\s*black#married\\s+", c(3221.616, 12.42687), tol = 1e-2)

  e2c <- manual_section(res, "EX2C", "EX3_DEF")
  expect_manual_num_approx(e2c, "EX2C_NSTR", 3, tol = 0)
  expect_manual_num_approx(e2c, "EX2C_OMIT", 3, tol = 0)
  expect_manual_output_match(e2c, "3 strata omitted")
  expect_manual_row_approx(e2c, "^\\s*single#age20\\+\\s+", c(3312.012, 24.2869), tol = 1e-2)
  expect_manual_row_approx(e2c, "^\\s*married#age<20\\s+", c(3287.301, 34.15988), tol = 1e-2)

  e3d <- manual_section(res, "EX3_DEF", "EX3_DS")
  expect_manual_num_approx(e3d, "EX3_DEF_DF", 9947, tol = 0)
  expect_manual_row_approx(e3d, "^\\s*single#age<20\\s+", c(2075.5, 124.9501, 1830.573, 2320.428), tol = 1e-1)

  e3ds <- manual_section(res, "EX3_DS")
  expect_manual_num_approx(e3ds, "EX3_DS_DF", 545, tol = 0)
  expect_manual_row_approx(e3ds, "^\\s*single#age20\\+\\s+", c(2134.647, 55.15979, 143, 2025.613, 2243.681), tol = 1e-1)
  expect_manual_row_approx(e3ds, "^\\s*single#age<20\\s+", c(2075.5, 124.9501, 51, 1824.653, 2326.348), tol = 1e-1)
  expect_manual_row_approx(e3ds, "^\\s*married#age20\\+\\s+", c(2510.732, 53.95117, 331, 2404.602, 2616.863), tol = 1e-1)
  expect_manual_row_approx(e3ds, "^\\s*married#age<20\\s+", c(2022.438, 136.7508, 5, 1670.909, 2373.967), tol = 1e-1)
})

test_that("subpopulationestimation manual 011: R survey subset() oracle", {
  dd <- load_svy_dta("nhanes2d")
  des <- survey::svydesign(id = ~psu, strata = ~strata, weights = ~finalwgt, data = dd, nest = TRUE)
  rm <- survey::svymean(~heartatk, subset(des, female == 1), na.rm = TRUE)

  res <- run_manual_example(
    c(
      'use "nhanes2d.dta", clear',
      "svy, subpop(female): mean heartatk",
      'display "R_B=" %16.10g _b[heartatk]',
      'display "R_SE=" %16.10g _se[heartatk]'
    ),
    data = "nhanes2d"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", as.numeric(coef(rm)), tol = 1e-6)
  expect_manual_num_approx(res, "R_SE", as.numeric(survey::SE(rm)), tol = 1e-6)
})
