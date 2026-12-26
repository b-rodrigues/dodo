# Stata 19 Base Reference Manual — pkshape
# https://www.stata.com/manuals/rpkshape.pdf
#
# Example 1: chowliu.dta (numeric sequence, default variable names)
#   use "chowliu.dta", clear
#   list, sep(4)
#   pkshape id seq period1 period2, order(RT TR)
#   sort seq id period
#   list, sep(8)
#
# Example 2: music.dta (string sequence, 5x5 Latin square + ANOVA)
#   use "music.dta", clear
#   list
#   pkshape id seq day1 day2 day3 day4 day5
#   sort id period
#   list, sep(0)
#   anova outcome sequence period treat
#
# Example 3: applesales.dta (numeric sequence, renamed sequence/treatment + ANOVA)
#   use "applesales.dta", clear
#   list, sep(2)
#   pkshape id seq p1 p2 p3, order(bca abc cab) seq(pattern) treat(displays)
#   anova outcome pattern period displays id|pattern
#
# Quick start / Options: washout period with 0, custom outcome/carryover/period
# names, and error cases for order() with numeric vs string sequence.

test_that("pkshape: Example 1 (chowliu.dta) output, data, and value labels", {
  res <- run_manual_example(
    c(
      'use "chowliu.dta", clear',
      "list, sep(4)",
      "pkshape id seq period1 period2, order(RT TR)",
      "sort seq id period",
      "list, sep(8)",
      'save "chowliu_shaped.dta", replace'
    ),
    data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Pre-reshape list output
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+74\\.675\\s+73\\.675")
  expect_manual_output_match(res, "13\\.\\s+2\\s+2\\s+74\\.825\\s+37\\.35")
  expect_manual_output_match(res, "24\\.\\s+22\\s+2\\s+91\\.725\\s+114\\.05")

  # Post-reshape list output (manual p. 4)
  expect_manual_output_match(res, "1\\.\\s+1\\s+RT\\s+74\\.675\\s+R\\s+0\\s+1")
  expect_manual_output_match(res, "2\\.\\s+1\\s+RT\\s+73\\.675\\s+T\\s+R\\s+2")
  expect_manual_output_match(res, "12\\.\\s+12\\s+RT\\s+68\\.7\\s+T\\s+R\\s+2")
  expect_manual_output_match(res, "24\\.\\s+24\\s+RT\\s+74\\.575\\s+T\\s+R\\s+2")
  expect_manual_output_match(res, "25\\.\\s+2\\s+TR\\s+74\\.825\\s+T\\s+0\\s+1")
  expect_manual_output_match(res, "26\\.\\s+2\\s+TR\\s+37\\.35\\s+R\\s+T\\s+2")
  expect_manual_output_match(res, "48\\.\\s+22\\s+TR\\s+114\\.05\\s+R\\s+T\\s+2")

  dta_path <- file.path(res$workdir, "chowliu_shaped.dta")
  expect_true(file.exists(dta_path), info = res$output)
  if (file.exists(dta_path)) {
    df <- haven::read_dta(dta_path)
    expect_equal(nrow(df), 48L)
    expect_equal(names(df), c("id", "sequence", "outcome", "treat", "carry", "period"))
    seq_lbl <- attr(df$sequence, "labels")
    trt_lbl <- attr(df$treat, "labels")
    car_lbl <- attr(df$carry, "labels")
    expect_false(is.null(seq_lbl))
    expect_false(is.null(trt_lbl))
    expect_false(is.null(car_lbl))
    if (!is.null(seq_lbl)) {
      expect_true(all(c("RT", "TR") %in% names(seq_lbl)))
    }
    if (!is.null(trt_lbl)) {
      expect_true(all(c("0", "R", "T") %in% names(trt_lbl)))
    }
    if (!is.null(car_lbl)) {
      expect_true(all(c("0", "R", "T") %in% names(car_lbl)))
    }
    expect_equal(as.numeric(df$id[1:4]), c(1, 1, 4, 4))
    expect_equal(as.numeric(df$outcome[1:2]), c(74.675, 73.675), tolerance = 1e-6)
    expect_equal(as.numeric(df$outcome[47:48]), c(91.725, 114.05), tolerance = 1e-6)
    expect_equal(as.numeric(df$period[1:4]), c(1, 2, 1, 2))
  }
})

test_that("pkshape: Example 2 (music.dta) string sequence and ANOVA", {
  res <- run_manual_example(
    c(
      'use "music.dta", clear',
      "list",
      "pkshape id seq day1 day2 day3 day4 day5",
      "sort id period",
      "list, sep(0)",
      'save "music_shaped.dta", replace',
      "anova outcome sequence period treat"
    ),
    data = c("music")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Pre-reshape list output
  expect_manual_output_match(res, "1\\.\\s+1\\s+dcabe\\s+18\\s+17\\s+14\\s+21\\s+17")
  expect_manual_output_match(res, "5\\.\\s+5\\s+bedca\\s+21\\s+26\\s+26\\s+31\\s+7")

  # Post-reshape list output (manual p. 6)
  expect_manual_output_match(res, "1\\.\\s+1\\s+dcabe\\s+18\\s+d\\s+0\\s+1")
  expect_manual_output_match(res, "2\\.\\s+1\\s+dcabe\\s+17\\s+c\\s+d\\s+2")
  expect_manual_output_match(res, "5\\.\\s+1\\s+dcabe\\s+17\\s+e\\s+b\\s+5")
  expect_manual_output_match(res, "6\\.\\s+2\\s+cbead\\s+13\\s+c\\s+0\\s+1")
  expect_manual_output_match(res, "11\\.\\s+3\\s+adbec\\s+7\\s+a\\s+0\\s+1")
  expect_manual_output_match(res, "16\\.\\s+4\\s+eacdb\\s+17\\s+e\\s+0\\s+1")
  expect_manual_output_match(res, "21\\.\\s+5\\s+bedca\\s+21\\s+b\\s+0\\s+1")
  expect_manual_output_match(res, "25\\.\\s+5\\s+bedca\\s+7\\s+a\\s+c\\s+5")

  # Saved dataset check
  dta_path <- file.path(res$workdir, "music_shaped.dta")
  expect_true(file.exists(dta_path), info = res$output)
  if (file.exists(dta_path)) {
    df <- haven::read_dta(dta_path)
    expect_equal(nrow(df), 25L)
    expect_equal(names(df), c("id", "sequence", "outcome", "treat", "carry", "period"))
    expect_true(all(c("dcabe", "cbead", "adbec", "eacdb", "bedca") %in% names(attr(df$sequence, "labels"))))
    expect_true(all(c("0", "a", "b", "c", "d", "e") %in% names(attr(df$treat, "labels"))))
  }

  # ANOVA table (manual p. 6)
  expect_manual_row_approx(res, "^\\s*Number of obs\\s*=", c(25, 0.8666), tol = 1e-4, label = "N, R2")
  expect_manual_row_approx(res, "^\\s*Root MSE\\s*=", c(3.96232, 0.7331), tol = 1e-4, label = "RMSE, Adj R2")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(1223.6, 12, 101.96667, 6.49, 0.0014), tol = 1e-2, label = "Model")
  expect_manual_row_approx(res, "^\\s*sequence\\s+", c(82, 4, 20.5, 1.31, 0.3226), tol = 1e-2, label = "sequence")
  expect_manual_row_approx(res, "^\\s*period\\s+", c(477.2, 4, 119.3, 7.60, 0.0027), tol = 1e-2, label = "period")
  expect_manual_row_approx(res, "^\\s*treat\\s+", c(664.4, 4, 166.1, 10.58, 0.0007), tol = 1e-2, label = "treat")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(188.4, 12, 15.7), tol = 1e-2, label = "Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(1412, 24, 58.833333), tol = 1e-2, label = "Total")
})

test_that("pkshape: Example 3 (applesales.dta) custom names and nested ANOVA", {
  res <- run_manual_example(
    c(
      'use "applesales.dta", clear',
      "list, sep(2)",
      "pkshape id seq p1 p2 p3, order(bca abc cab) seq(pattern) treat(displays)",
      'save "applesales_shaped.dta", replace',
      "anova outcome pattern period displays id|pattern"
    ),
    data = c("applesales")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Pre-reshape list output
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+9\\s+12\\s+15\\s+1")
  expect_manual_output_match(res, "6\\.\\s+6\\s+3\\s+5\\s+20\\s+4\\s+2")

  # Saved dataset check
  dta_path <- file.path(res$workdir, "applesales_shaped.dta")
  expect_true(file.exists(dta_path), info = res$output)
  if (file.exists(dta_path)) {
    df <- haven::read_dta(dta_path)
    expect_equal(nrow(df), 18L)
    expect_true(all(c("id", "pattern", "outcome", "displays", "carry", "period") %in% names(df)))
    expect_true(all(c("bca", "abc", "cab") %in% names(attr(df$pattern, "labels"))))
    expect_true(all(c("0", "a", "b", "c") %in% names(attr(df$displays, "labels"))))
  }

  # ANOVA table (manual p. 7)
  expect_manual_row_approx(res, "^\\s*Number of obs\\s*=", c(18, 0.9562), tol = 1e-4, label = "N, R2")
  expect_manual_row_approx(res, "^\\s*Root MSE\\s*=", c(1.59426, 0.9069), tol = 1e-4, label = "RMSE, Adj R2")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(443.66667, 9, 49.296296, 19.40, 0.0002), tol = 1e-2, label = "Model")
  expect_manual_row_approx(res, "^\\s*pattern\\s+", c(0.33333333, 2, 0.16666667, 0.07, 0.9370), tol = 1e-2, label = "pattern")
  expect_manual_row_approx(res, "^\\s*period\\s+", c(233.33333, 2, 116.66667, 45.90, 0.0000), tol = 1e-2, label = "period")
  expect_manual_row_approx(res, "^\\s*displays\\s+", c(189, 2, 94.5, 37.18, 0.0001), tol = 1e-2, label = "displays")
  expect_manual_row_approx(res, "^\\s*id\\|pattern\\s+", c(21, 3, 7, 2.75, 0.1120), tol = 1e-2, label = "id|pattern")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(20.333333, 8, 2.5416667), tol = 1e-2, label = "Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(464, 17, 27.294118), tol = 1e-2, label = "Total")
})

test_that("pkshape: washout period and custom outcome/carryover/period options", {
  res <- run_manual_example(
    c(
      "clear",
      "input id seq tvar1 tvar2 tvar3",
      "1 1 10 0 20",
      "2 2 15 0 25",
      "end",
      "pkshape id seq tvar1 tvar2 tvar3, order(T0R R0T) outcome(y) carryover(co) period(per)",
      "sort id per",
      "list",
      'save "washout.dta", replace'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+T0R\\s+10\\s+T\\s+0\\s+1")
  expect_manual_output_match(res, "2\\.\\s+1\\s+T0R\\s+0\\s+0\\s+T\\s+2")
  expect_manual_output_match(res, "3\\.\\s+1\\s+T0R\\s+20\\s+R\\s+0\\s+3")
  expect_manual_output_match(res, "4\\.\\s+2\\s+R0T\\s+15\\s+R\\s+0\\s+1")
  expect_manual_output_match(res, "5\\.\\s+2\\s+R0T\\s+0\\s+0\\s+R\\s+2")
  expect_manual_output_match(res, "6\\.\\s+2\\s+R0T\\s+25\\s+T\\s+0\\s+3")

  dta_path <- file.path(res$workdir, "washout.dta")
  expect_true(file.exists(dta_path), info = res$output)
  if (file.exists(dta_path)) {
    df <- haven::read_dta(dta_path)
    expect_equal(nrow(df), 6L)
    expect_equal(names(df), c("id", "sequence", "y", "treat", "co", "per"))
  }
})

test_that("pkshape: order() validation errors for numeric and string sequence", {
  res_num <- run_manual_example(
    c(
      'use "chowliu.dta", clear',
      "capture noisily pkshape id seq period1 period2",
      'display "RC_NUM=" _rc'
    ),
    data = c("chowliu")
  )
  on.exit(unlink(res_num$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_num$status, 0L, info = res_num$output)
  expect_true(manual_num(res_num, "RC_NUM") != 0, info = res_num$output)

  res_str <- run_manual_example(
    c(
      'use "music.dta", clear',
      "capture noisily pkshape id seq day1 day2 day3 day4 day5, order(dcabe cbead adbec eacdb bedca)",
      'display "RC_STR=" _rc'
    ),
    data = c("music")
  )
  on.exit(unlink(res_str$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_str$status, 0L, info = res_str$output)
  expect_true(manual_num(res_str, "RC_STR") != 0, info = res_str$output)
})
