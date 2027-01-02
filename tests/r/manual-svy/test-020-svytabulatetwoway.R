# Stata 19 Survey Data Reference Manual — svy: tabulate twoway
# https://www.stata.com/manuals/svysvytabulatetwoway.pdf
#
# Examples 1-4: race x diabetes (default, replay row, r(111) replay row ci,
# row se ci format(%7.4f), ratio diablk/black), svy_tabopt tab(income) row,
# subpop(male) highbp x sizplace with all 8 test stats, collect export table2.html,
# plus verified R survey::svychisq oracle.

test_that("svytabulatetwoway manual 020: examples 1-2 race x diabetes and tab(income)", {
  res <- run_manual_example(
    c(
      'display "EX1A"',
      'use "nhanes2b.dta", clear',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svy: tabulate race diabetes",
      'display "EX1_CUN=" %12.6f e(cun_Pear)',
      'display "EX1_F=" %12.6f e(F_Pear)',
      'display "EX1_DF1=" %12.6f e(df1_Pear)',
      'display "EX1_DF2=" %12.6f e(df2_Pear)',
      'display "EX1B_REPLAY"',
      "svy: tabulate, row",
      'display "EX1C_ERR"',
      "capture svy: tabulate, row ci",
      'display "EX1C_RC=" _rc',
      'display "EX1D"',
      "svy: tabulate race diabetes, row se ci format(%7.4f)",
      'display "EX1E_RATIO"',
      "drop black",
      "generate black = (race==2) if !missing(race)",
      "generate diablk = diabetes*black",
      "svy: ratio diablk/black",
      'display "EX2"',
      'use "svy_tabopt.dta", clear',
      "svy: tabulate gender race, tab(income) row",
      'display "EX2_CUN=" %12.6f e(cun_Pear)',
      'display "EX2_F=" %12.6f e(F_Pear)',
      'display "EX2_DF1=" %12.6f e(df1_Pear)',
      'display "EX2_DF2=" %12.6f e(df2_Pear)',
      'display "EX2_P=" %12.6f e(p_Pear)'
    ),
    data = c("nhanes2b", "svy_tabopt")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1B_REPLAY")
  expect_manual_num_approx(e1a, "EX1_CUN", 21.3483, tol = 1e-2)
  expect_manual_num_approx(e1a, "EX1_F", 15.0056, tol = 1e-2)
  expect_manual_num_approx(e1a, "EX1_DF1", 1.52, tol = 0.02)
  expect_manual_num_approx(e1a, "EX1_DF2", 47.26, tol = 0.05)

  e1b <- manual_section(res, "EX1B_REPLAY", "EX1C_ERR")
  expect_manual_row_approx(e1b, "^\\s*White\\s+", c(0.968, 0.032, 1), tol = 1e-3)
  expect_manual_row_approx(e1b, "^\\s*Black\\s+", c(0.941, 0.059, 1), tol = 1e-3)
  expect_manual_row_approx(e1b, "^\\s*Other\\s+", c(0.9797, 0.0203, 1), tol = 1e-3)

  expect_manual_num_approx(res, "EX1C_RC", 111, tol = 0)

  e1d <- manual_section(res, "EX1D", "EX1E_RATIO")
  expect_manual_output_match(e1d, "0\\.9680")
  expect_manual_output_match(e1d, "0\\.0477,0\\.0729")

  e1e <- manual_section(res, "EX1E_RATIO", "EX2")
  expect_manual_row_approx(e1e, "^\\s*_ratio_1\\s+", c(0.0590349, 0.0061443, 0.0465035, 0.0715662), tol = 1e-4)

  e2 <- manual_section(res, "EX2")
  expect_manual_num_approx(e2, "EX2_CUN", 3.6241, tol = 1e-2)
  expect_manual_num_approx(e2, "EX2_F", 0.8626, tol = 1e-2)
  expect_manual_num_approx(e2, "EX2_DF1", 1.91, tol = 0.02)
  expect_manual_num_approx(e2, "EX2_DF2", 59.12, tol = 0.1)
  expect_manual_num_approx(e2, "EX2_P", 0.4227, tol = 1e-2)
})

test_that("svytabulatetwoway manual 020: examples 3-4 all 8 test stats and collect export", {
  res <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      'display "EX3"',
      "generate male = (sex==1) if !missing(sex)",
      "svy, subpop(male): tabulate highbp sizplace, col obs pearson lr null wald llwald noadj",
      'display "P_CUN=" %12.6f e(cun_Pear)',
      'display "P_F=" %12.6f e(F_Pear)',
      'display "P_DF1=" %12.6f e(df1_Pear)',
      'display "P_DF2=" %12.6f e(df2_Pear)',
      'display "P_P=" %12.6f e(p_Pear)',
      'display "PN_F=" %12.6f e(F_Penl)',
      'display "PN_DF1=" %12.6f e(df1_Penl)',
      'display "PN_DF2=" %12.6f e(df2_Penl)',
      'display "PN_P=" %12.6f e(p_Penl)',
      'display "LR_CUN=" %12.6f e(cun_LR)',
      'display "LR_F=" %12.6f e(F_LR)',
      'display "LR_P=" %12.6f e(p_LR)',
      'display "LRN_F=" %12.6f e(F_LRnl)',
      'display "LRN_P=" %12.6f e(p_LRnl)',
      'display "W_CUN=" %12.6f e(cun_Wald)',
      'display "W_FUN=" %12.6f e(Fun_Wald)',
      'display "W_F=" %12.6f e(F_Wald)',
      'display "W_P=" %12.6f e(p_Wald)',
      'display "LLW_CUN=" %12.6f e(cun_LLW)',
      'display "LLW_FUN=" %12.6f e(Fun_LLW)',
      'display "LLW_F=" %12.6f e(F_LLW)',
      'display "LLW_P=" %12.6f e(p_LLW)',
      'display "EX4"',
      "svy: tabulate race diabetes, row se ci format(%7.4f) collect",
      "collect dir",
      "collect label list race",
      "collect label list diabetes",
      "collect layout",
      'collect export "table2.html", replace'
    ),
    data = "nhanes2b"
  )
  expect_identical(res$status, 0L, info = res$output)

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_num_approx(e3, "P_CUN", 114.9556, tol = 0.05)
  expect_manual_num_approx(e3, "P_F", 2.4281, tol = 0.02)
  expect_manual_num_approx(e3, "P_DF1", 5.48, tol = 0.05)
  expect_manual_num_approx(e3, "P_DF2", 169.80, tol = 0.5)
  expect_manual_num_approx(e3, "P_P", 0.0325, tol = 0.002)
  expect_manual_num_approx(e3, "PN_F", 2.1460, tol = 0.02)
  expect_manual_num_approx(e3, "PN_DF1", 5.33, tol = 0.05)
  expect_manual_num_approx(e3, "PN_DF2", 165.13, tol = 0.5)
  expect_manual_num_approx(e3, "PN_P", 0.0584, tol = 0.002)
  expect_manual_num_approx(e3, "LR_CUN", 116.5144, tol = 0.05)
  expect_manual_num_approx(e3, "LR_F", 2.4610, tol = 0.02)
  expect_manual_num_approx(e3, "LR_P", 0.0305, tol = 0.002)
  expect_manual_num_approx(e3, "LRN_F", 2.1751, tol = 0.02)
  expect_manual_num_approx(e3, "LRN_P", 0.0552, tol = 0.002)
  expect_manual_num_approx(e3, "W_CUN", 11.1739, tol = 0.05)
  expect_manual_num_approx(e3, "W_FUN", 1.5963, tol = 0.02)
  expect_manual_num_approx(e3, "W_F", 1.2873, tol = 0.02)
  expect_manual_num_approx(e3, "W_P", 0.2967, tol = 0.005)
  expect_manual_num_approx(e3, "LLW_CUN", 14.9598, tol = 0.05)
  expect_manual_num_approx(e3, "LLW_FUN", 2.1371, tol = 0.02)
  expect_manual_num_approx(e3, "LLW_F", 1.7235, tol = 0.02)
  expect_manual_num_approx(e3, "LLW_P", 0.1490, tol = 0.005)

  e4 <- manual_section(res, "EX4")
  expect_manual_output_match(e4, "Tabulate")
  expect_manual_output_match(e4, "table2\\.html")
  expect_true(file.exists(file.path(res$workdir, "table2.html")))
})

test_that("svytabulatetwoway manual 020: R survey::svychisq oracle on nhanes2b", {
  db <- load_svy_dta("nhanes2b")
  des <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~finalwgt, data = db, nest = TRUE)
  rc <- survey::svychisq(~race + diabetes, des, statistic = "F")

  res <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      "svy: tabulate race diabetes",
      'display "R_F=" %16.10g e(F_Pear)',
      'display "R_DF1=" %16.10g e(df1_Pear)',
      'display "R_DF2=" %16.10g e(df2_Pear)',
      'display "R_P=" %16.10g e(p_Pear)'
    ),
    data = "nhanes2b"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_F", as.numeric(rc$statistic), tol = 1e-3)
  expect_manual_num_approx(res, "R_DF1", as.numeric(rc$parameter["ndf"]), tol = 1e-3)
  expect_manual_num_approx(res, "R_DF2", as.numeric(rc$parameter["ddf"]), tol = 1e-2)
  expect_manual_num_approx(res, "R_P", as.numeric(rc$p.value), tol = 1e-5)
})
