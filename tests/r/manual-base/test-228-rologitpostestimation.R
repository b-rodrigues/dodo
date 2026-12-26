# Stata 19 Base Reference Manual — ologit postestimation
# https://www.stata.com/manuals/rologitpostestimation.pdf
#
# All offline examples from the manual (fullauto.dta):
#   Example 1: predict predicted probabilities + list missing rep77 rows
#   Technical note: predict, xb and manual probability formulas using _b[/cut*]
#   Example 2: estat parallel (StataNow), tabulate rep77, collapse r7, refit ologit,
#              and estat parallel on the 3-category collapsed model

rologitpe_slice <- function(res, start_marker, end_marker = NULL) {
  i0 <- which(res$lines == start_marker)
  if (length(i0) == 0L) {
    return(list(lines = character(), output = res$output, workdir = res$workdir, status = res$status))
  }
  i0 <- i0[[1L]] + 1L
  i1 <- if (is.null(end_marker)) {
    length(res$lines)
  } else {
    j <- which(res$lines == end_marker)
    if (length(j) == 0L) length(res$lines) else j[[1L]] - 1L
  }
  lines <- if (i0 <= i1) res$lines[i0:i1] else character()
  list(lines = lines, output = paste(lines, collapse = "\n"), workdir = res$workdir, status = res$status)
}

test_that("ologitpostestimation: Example 1 predict probabilities and list all 8 rows", {
  res <- run_manual_example(
    c(
      'use "fullauto.dta", clear',
      "ologit rep77 foreign length mpg",
      'display "=== EX1_PREDICT ==="',
      "predict poor fair avg good exc",
      'display "=== EX1_LIST ==="',
      "list exc good make model rep78 if rep77>=., sep(4) divider",
      'display "=== EX1_SUM ==="',
      "generate double psum = poor + fair + avg + good + exc",
      "quietly summarize psum",
      'display "PSUM_MIN=" %12.9f r(min)',
      'display "PSUM_MAX=" %12.9f r(max)',
      'display "=== EX1_END ==="',
      # Technical note: manual probability calculation via xb and _b[/cut*]
      "predict score, xb",
      "generate probgood = 1/(1+exp(score-_b[/cut4])) - 1/(1+exp(score-_b[/cut3]))",
      "generate probexc = 1 - 1/(1+exp(score-_b[/cut4]))",
      "generate double diff_good = abs(probgood - good)",
      "generate double diff_exc = abs(probexc - exc)",
      "quietly summarize diff_good",
      'display "MAX_DIFF_GOOD=" r(max)',
      "quietly summarize diff_exc",
      'display "MAX_DIFF_EXC=" r(max)',
      'display "=== TECH_LIST ==="',
      "list probexc probgood make model rep78 if rep77>=., sep(4) divider",
      'display "=== TECH_END ==="'
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  ex1_pred <- rologitpe_slice(res, "=== EX1_PREDICT ===", "=== EX1_LIST ===")
  expect_manual_output_match(ex1_pred, "\\(option pr assumed; predicted probabilities\\)")

  ex1_list <- rologitpe_slice(res, "=== EX1_LIST ===", "=== EX1_SUM ===")
  expect_manual_output_match(ex1_list, "\\bexc\\s+good\\s+make\\s+model\\s+rep78\\b")

  ex1_rows <- list(
    list(obs = 3L,  exc = 0.0033341, good = 0.0393056, make = "AMC",     model = "Spirit",  rep78 = "\\."),
    list(obs = 10L, exc = 0.0098392, good = 0.1070041, make = "Buick",   model = "Opel",    rep78 = "\\."),
    list(obs = 32L, exc = 0.0023406, good = 0.0279497, make = "Ford",    model = "Fiesta",  rep78 = "Good"),
    list(obs = 44L, exc = 0.015697,  good = 0.1594413, make = "Merc\\.", model = "Monarch", rep78 = "Average"),
    list(obs = 53L, exc = 0.065272,  good = 0.4165188, make = "Peugeot", model = "604",     rep78 = "\\."),
    list(obs = 56L, exc = 0.005187,  good = 0.059727,  make = "Plym\\.", model = "Horizon", rep78 = "Average"),
    list(obs = 57L, exc = 0.0261461, good = 0.2371826, make = "Plym\\.", model = "Sapporo", rep78 = "\\."),
    list(obs = 63L, exc = 0.0294961, good = 0.2585825, make = "Pont\\.", model = "Phoenix", rep78 = "\\.")
  )
  for (r in ex1_rows) {
    expect_manual_row_approx(
      ex1_list,
      sprintf("^\\s*%d\\.\\s+", r$obs),
      c(r$exc, r$good),
      tol = 1e-6,
      label = sprintf("Ex1 row %d", r$obs)
    )
    expect_manual_output_match(
      ex1_list,
      sprintf("^\\s*%d\\.\\s+.*%s\\s+%s\\s+%s\\s*$", r$obs, r$make, r$model, r$rep78)
    )
  }

  # Predicted probabilities sum to 1 across the 5 outcome categories
  expect_equal(manual_num(res, "PSUM_MIN"), 1.0, tolerance = 1e-7)
  expect_equal(manual_num(res, "PSUM_MAX"), 1.0, tolerance = 1e-7)

  # Technical note: manual calculation using xb and _b[/cut3], _b[/cut4] matches predict
  # (default float32 storage in generate/predict yields rounding differences ~2e-7).
  expect_lt(manual_num(res, "MAX_DIFF_GOOD"), 5e-7)
  expect_lt(manual_num(res, "MAX_DIFF_EXC"), 5e-7)

  tech_list <- rologitpe_slice(res, "=== TECH_LIST ===", "=== TECH_END ===")
  for (r in ex1_rows) {
    expect_manual_row_approx(
      tech_list,
      sprintf("^\\s*%d\\.\\s+", r$obs),
      c(r$exc, r$good),
      tol = 1e-6,
      label = sprintf("Tech note row %d", r$obs)
    )
  }
})

test_that("ologitpostestimation: Example 2 tabulate and collapsed 3-category ologit", {
  res <- run_manual_example(
    c(
      'use "fullauto.dta", clear',
      'display "=== TAB_REP77 ==="',
      "tabulate rep77, nolabel",
      'display "=== COLLAPSE ==="',
      "generate r7 = rep77",
      "replace r7 = 2 if r7 == 1",
      "replace r7 = 4 if r7 == 5",
      'display "=== OLOGIT_R7 ==="',
      "ologit r7 foreign length mpg",
      'display "E_N=" e(N)',
      'display "E_LL=" %12.6f e(ll)',
      'display "E_LL0=" %12.6f e(ll_0)',
      'display "E_CHI2=" %10.2f e(chi2)',
      'display "E_P=" %10.4f e(p)',
      'display "E_R2P=" %10.4f e(r2_p)',
      'display "E_DFM=" e(df_m)',
      'display "E_KCAT=" e(k_cat)',
      'display "=== END ==="'
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  tab_blk <- rologitpe_slice(res, "=== TAB_REP77 ===", "=== COLLAPSE ===")
  expect_manual_output_match(tab_blk, "Freq\\.\\s+Percent\\s+Cum\\.")
  expect_manual_row_approx(tab_blk, "^\\s*1\\s+", c(3, 4.55, 4.55), tol = 0.005, label = "tab 1")
  expect_manual_row_approx(tab_blk, "^\\s*2\\s+", c(11, 16.67, 21.21), tol = 0.005, label = "tab 2")
  expect_manual_row_approx(tab_blk, "^\\s*3\\s+", c(27, 40.91, 62.12), tol = 0.005, label = "tab 3")
  expect_manual_row_approx(tab_blk, "^\\s*4\\s+", c(20, 30.30, 92.42), tol = 0.005, label = "tab 4")
  expect_manual_row_approx(tab_blk, "^\\s*5\\s+", c(5, 7.58, 100.00), tol = 0.005, label = "tab 5")
  expect_manual_row_approx(tab_blk, "^\\s*Total\\s+", c(66, 100.00), tol = 0.005, label = "tab Total")

  col_blk <- rologitpe_slice(res, "=== COLLAPSE ===", "=== OLOGIT_R7 ===")
  expect_manual_output_match(col_blk, "\\(8 missing values generated\\)")
  expect_manual_output_match(col_blk, "\\(3 real changes made\\)")
  expect_manual_output_match(col_blk, "\\(5 real changes made\\)")

  fit_blk <- rologitpe_slice(res, "=== OLOGIT_R7 ===", "=== END ===")
  expect_manual_output_match(fit_blk, "Iteration 0:\\s+(?:Log|log) likelihood\\s*=\\s*-70\\.110919")
  expect_manual_output_match(fit_blk, "Ordered logistic regression\\s+Number of obs\\s*=\\s+66")
  expect_manual_output_match(fit_blk, "LR chi2\\(3\\)\\s*=\\s+21\\.28")
  expect_manual_output_match(fit_blk, "Prob > chi2\\s*=\\s+0\\.0001")
  expect_manual_output_match(fit_blk, "Log likelihood\\s*=\\s+-59\\.473274\\s+Pseudo R2\\s*=\\s+0\\.1517")

  expect_manual_row_approx(
    fit_blk, "^\\s*foreign\\s+",
    c(2.804298, 0.8376428, 3.35, 0.001, 1.162548, 4.446047),
    tol = 1e-5, label = "r7 foreign"
  )
  expect_manual_row_approx(
    fit_blk, "^\\s*length\\s+",
    c(0.0900057, 0.0265638, 3.39, 0.001, 0.0379417, 0.1420698),
    tol = 1e-5, label = "r7 length"
  )
  expect_manual_row_approx(
    fit_blk, "^\\s*mpg\\s+",
    c(0.2766396, 0.0913218, 3.03, 0.002, 0.0976522, 0.455627),
    tol = 1e-5, label = "r7 mpg"
  )
  expect_manual_row_approx(
    fit_blk, "^\\s*/cut1\\s+",
    c(22.10749, 6.759157, 8.859785, 35.35519),
    tol = 1e-4, label = "r7 /cut1"
  )
  expect_manual_row_approx(
    fit_blk, "^\\s*/cut2\\s+",
    c(24.37357, 6.880472, 10.88809, 37.85904),
    tol = 1e-4, label = "r7 /cut2"
  )

  expect_identical(manual_num(res, "E_N"), 66)
  expect_equal(manual_num(res, "E_LL"), -59.473274, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_LL0"), -70.110919, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_CHI2"), 21.28, tolerance = 0.005)
  expect_equal(manual_num(res, "E_P"), 0.0001, tolerance = 0.0001)
  expect_equal(manual_num(res, "E_R2P"), 0.1517, tolerance = 0.0001)
  expect_identical(manual_num(res, "E_DFM"), 3)
  expect_identical(manual_num(res, "E_KCAT"), 3)
})

test_that("ologitpostestimation: Example 2 estat parallel (5-category model, StataNow)", {
  res <- run_manual_example(
    c(
      'use "fullauto.dta", clear',
      "ologit rep77 foreign length mpg",
      'display "=== EP5 ==="',
      "estat parallel",
      'display "R_DF=" r(df)',
      'display "R_BRANT=" r(brant)',
      'display "R_P_BRANT=" r(p_brant)',
      'display "R_LR=" r(lr)',
      'display "R_P_LR=" r(p_lr)',
      'display "R_SCORE=" r(score)',
      'display "R_P_SCORE=" r(p_score)',
      'display "R_WALD=" r(wald)',
      'display "R_P_WALD=" r(p_wald)',
      'display "R_WGOULD=" r(wgould)',
      'display "R_P_WGOULD=" r(p_wgould)',
      'display "R_RES_R=" rowsof(r(results))',
      'display "R_RES_C=" colsof(r(results))',
      'display "=== END ==="'
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  ep5 <- rologitpe_slice(res, "=== EP5 ===", "=== END ===")
  expect_manual_output_match(ep5, "Tests of proportional odds assumption")
  expect_manual_output_match(ep5, "Number of obs\\s*=\\s*66")
  expect_manual_output_match(ep5, "Number of predictors\\s*=\\s*3")
  expect_manual_output_match(ep5, "Number of outcome levels\\s*=\\s*5")
  expect_manual_output_match(ep5, "Degrees of freedom\\s*=\\s*9")
  expect_manual_output_match(ep5, "Test\\s+chi2\\s+P>chi2")

  expect_manual_row_approx(ep5, "^\\s*Brant\\s+", c(9.89864, 0.359), tol = 1e-3, label = "EP5 Brant")
  expect_manual_row_approx(ep5, "^\\s*Likelihood-ratio\\s+", c(26.2457, 0.002), tol = 1e-3, label = "EP5 LR")
  expect_manual_row_approx(ep5, "^\\s*Score\\s+", c(22.5998, 0.007), tol = 1e-3, label = "EP5 Score")
  expect_manual_row_approx(ep5, "^\\s*Wald\\s+", c(9.08136, 0.430), tol = 1e-3, label = "EP5 Wald")
  expect_manual_row_approx(ep5, "^\\s*Wolfe-\\s*Gould\\s+", c(19.1206, 0.024), tol = 1e-3, label = "EP5 Wolfe-Gould")

  expect_identical(manual_num(res, "R_DF"), 9)
  expect_equal(manual_num(res, "R_BRANT"), 9.89864, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_BRANT"), 0.359, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_LR"), 26.2457, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P_LR"), 0.002, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_SCORE"), 22.5998, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P_SCORE"), 0.007, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_WALD"), 9.08136, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_WALD"), 0.430, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_WGOULD"), 19.1206, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_P_WGOULD"), 0.024, tolerance = 5e-4)
  expect_identical(manual_num(res, "R_RES_R"), 5)
  expect_identical(manual_num(res, "R_RES_C"), 2)
})

test_that("ologitpostestimation: Example 2 estat parallel (collapsed 3-category model, StataNow)", {
  res <- run_manual_example(
    c(
      'use "fullauto.dta", clear',
      "generate r7 = rep77",
      "replace r7 = 2 if r7 == 1",
      "replace r7 = 4 if r7 == 5",
      "ologit r7 foreign length mpg",
      'display "=== EP3 ==="',
      "estat parallel",
      'display "R_DF=" r(df)',
      'display "R_BRANT=" r(brant)',
      'display "R_P_BRANT=" r(p_brant)',
      'display "R_LR=" r(lr)',
      'display "R_P_LR=" r(p_lr)',
      'display "R_SCORE=" r(score)',
      'display "R_P_SCORE=" r(p_score)',
      'display "R_WALD=" r(wald)',
      'display "R_P_WALD=" r(p_wald)',
      'display "R_WGOULD=" r(wgould)',
      'display "R_P_WGOULD=" r(p_wgould)',
      'display "R_RES_R=" rowsof(r(results))',
      'display "R_RES_C=" colsof(r(results))',
      'display "=== END ==="'
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  ep3 <- rologitpe_slice(res, "=== EP3 ===", "=== END ===")
  expect_manual_output_match(ep3, "Tests of proportional odds assumption")
  expect_manual_output_match(ep3, "Number of obs\\s*=\\s*66")
  expect_manual_output_match(ep3, "Number of predictors\\s*=\\s*3")
  expect_manual_output_match(ep3, "Number of outcome levels\\s*=\\s*3")
  expect_manual_output_match(ep3, "Degrees of freedom\\s*=\\s*3")
  expect_manual_output_match(ep3, "Test\\s+chi2\\s+P>chi2")

  expect_manual_row_approx(ep3, "^\\s*Brant\\s+", c(2.01015, 0.570), tol = 1e-3, label = "EP3 Brant")
  expect_manual_row_approx(ep3, "^\\s*Likelihood-ratio\\s+", c(2.53614, 0.469), tol = 1e-3, label = "EP3 LR")
  expect_manual_row_approx(ep3, "^\\s*Score\\s+", c(2.40529, 0.493), tol = 1e-3, label = "EP3 Score")
  expect_manual_row_approx(ep3, "^\\s*Wald\\s+", c(2.50717, 0.474), tol = 1e-3, label = "EP3 Wald")
  expect_manual_row_approx(ep3, "^\\s*Wolfe-\\s*Gould\\s+", c(2.50687, 0.474), tol = 1e-3, label = "EP3 Wolfe-Gould")

  expect_identical(manual_num(res, "R_DF"), 3)
  expect_equal(manual_num(res, "R_BRANT"), 2.01015, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_BRANT"), 0.570, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_LR"), 2.53614, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_LR"), 0.469, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_SCORE"), 2.40529, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_SCORE"), 0.493, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_WALD"), 2.50717, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_WALD"), 0.474, tolerance = 5e-4)
  expect_equal(manual_num(res, "R_WGOULD"), 2.50687, tolerance = 5e-5)
  expect_equal(manual_num(res, "R_P_WGOULD"), 0.474, tolerance = 5e-4)
  expect_identical(manual_num(res, "R_RES_R"), 5)
  expect_identical(manual_num(res, "R_RES_C"), 2)
})
