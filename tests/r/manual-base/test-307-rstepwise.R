# Stata 19 Base Reference Manual — stepwise
# https://www.stata.com/manuals/rstepwise.pdf
#
# Covers Example 1 (single and grouped terms on auto.dta), stored results
# (e(stepwise) and underlying regress e() values), Remarks examples (sw synonym,
# parenthesized single-variable equivalence, hierarchical backward/forward,
# forward selection, backward/forward stepwise with pr() and pe(), lockterm1,
# logit/logistic with or and lr, redisplay, constant estimation sample with
# missing values and e(sample)), display options (noci, nopvalues), and
# Quick start factor-variable selection (i.rep78 vs (i.rep78)).

test_that("stepwise: manual example 1 backward selection (single and grouped terms)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress mpg c.weight##c.weight displ gear turn headroom i.foreign price",
      'display "E1_STEPWISE=" e(stepwise)',
      'display "E1_CMD=" e(cmd)',
      'display "E1_N=" e(N)',
      'display "E1_DFM=" e(df_m)',
      'display "E1_DFR=" e(df_r)',
      'display "E1_R2=" e(r2)',
      'display "E1_RMSE=" e(rmse)',
      'display "E1_MSS=" e(mss)',
      'display "E1_RSS=" e(rss)',
      "stepwise, pr(.2): regress mpg c.weight##c.weight (displ gear) turn headroom i.foreign price",
      'display "E2_STEPWISE=" e(stepwise)',
      'display "E2_N=" e(N)',
      'display "E2_DFM=" e(df_m)',
      'display "E2_DFR=" e(df_r)',
      'display "E2_R2=" e(r2)',
      'display "E2_RMSE=" e(rmse)',
      'display "E2_MSS=" e(mss)',
      'display "E2_RSS=" e(rss)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Manual Example 1, part 1: individual terms.
  expect_manual_output_match(res, "note:\\s+0b\\.foreign\\s+omitted\\s+because\\s+of\\s+estimability\\.")
  expect_manual_output_match(res, "Wald\\s+test,\\s+begin\\s+with\\s+full\\s+model:")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.7116\\s*>=\\s*0\\.2000,\\s*removing\\s+headroom")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6138\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.3278\\s*>=\\s*0\\.2000,\\s*removing\\s+price")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(5,\\s*68\\)\\s*=\\s*33\\.39")
  expect_manual_output_match(res, "Model\\s+1736\\.31455\\s+5\\s+347\\.262911\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+707\\.144906\\s+68\\s+10\\.3991898\\s+R-squared\\s+=\\s+0\\.7106")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.6893")
  expect_manual_output_match(res, "Total\\s+2443\\.45946\\s+73\\s+33\\.4720474\\s+Root\\s+MSE\\s+=\\s+3\\.2248")
  expect_manual_output_match(res, "weight\\s+-\\.0158002\\s+\\.0039169\\s+-4\\.03\\s+0\\.000\\s+-\\.0236162\\s+-\\.0079842")
  expect_manual_output_match(res, "c\\.weight\\s+1\\.77e-06\\s+6\\.20e-07\\s+2\\.86\\s+0\\.006\\s+5\\.37e-07\\s+3\\.01e-06")
  expect_manual_output_match(res, "Foreign\\s+-3\\.615107\\s+1\\.260844\\s+-2\\.87\\s+0\\.006\\s+-6\\.131082\\s+-1\\.099131")
  expect_manual_output_match(res, "gear_ratio\\s+2\\.011674\\s+1\\.468831\\s+1\\.37\\s+0\\.175\\s+-\\.9193321\\s+4\\.94268")
  expect_manual_output_match(res, "turn\\s+-\\.3087038\\s+\\.1763099\\s+-1\\.75\\s+0\\.084\\s+-\\.6605248\\s+\\.0431172")
  expect_manual_output_match(res, "_cons\\s+59\\.02133\\s+9\\.3903\\s+6\\.29\\s+0\\.000\\s+40\\.28327\\s+77\\.75938")

  # Stored results for part 1.
  expect_identical(manual_tag(res, "E1_STEPWISE"), "stepwise")
  expect_identical(manual_tag(res, "E1_CMD"), "regress")
  expect_equal(manual_num(res, "E1_N"), 74)
  expect_equal(manual_num(res, "E1_DFM"), 5)
  expect_equal(manual_num(res, "E1_DFR"), 68)
  expect_equal(manual_num(res, "E1_R2"), 0.7106, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1_RMSE"), 3.2248, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1_MSS"), 1736.31455, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1_RSS"), 707.144906, tolerance = 1e-4)

  # Manual Example 1, part 2: grouped term (displ gear).
  expect_manual_output_match(res, "p\\s*=\\s*0\\.3944\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement\\s+gear_ratio")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.2798\\s*>=\\s*0\\.2000,\\s*removing\\s+price")
  expect_manual_output_match(res, "F\\(4,\\s*69\\)\\s*=\\s*40\\.76")
  expect_manual_output_match(res, "Model\\s+1716\\.80842\\s+4\\s+429\\.202105\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+726\\.651041\\s+69\\s+10\\.5311745\\s+R-squared\\s+=\\s+0\\.7026")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.6854")
  expect_manual_output_match(res, "Total\\s+2443\\.45946\\s+73\\s+33\\.4720474\\s+Root\\s+MSE\\s+=\\s+3\\.2452")
  expect_manual_output_match(res, "weight\\s+-\\.0160341\\s+\\.0039379\\s+-4\\.07\\s+0\\.000\\s+-\\.0238901\\s+-\\.0081782")
  expect_manual_output_match(res, "c\\.weight\\s+1\\.70e-06\\s+6\\.21e-07\\s+2\\.73\\s+0\\.008\\s+4\\.58e-07\\s+2\\.94e-06")
  expect_manual_output_match(res, "Foreign\\s+-2\\.758668\\s+1\\.101772\\s+-2\\.50\\s+0\\.015\\s+-4\\.956643\\s+-\\.5606925")
  expect_manual_output_match(res, "turn\\s+-\\.2862724\\s+\\.176658\\s+-1\\.62\\s+0\\.110\\s+-\\.6386955\\s+\\.0661508")
  expect_manual_output_match(res, "_cons\\s+65\\.39216\\s+8\\.208778\\s+7\\.97\\s+0\\.000\\s+49\\.0161\\s+81\\.76823")

  # Stored results for part 2.
  expect_identical(manual_tag(res, "E2_STEPWISE"), "stepwise")
  expect_equal(manual_num(res, "E2_N"), 74)
  expect_equal(manual_num(res, "E2_DFM"), 4)
  expect_equal(manual_num(res, "E2_DFR"), 69)
  expect_equal(manual_num(res, "E2_R2"), 0.7026, tolerance = 1e-4)
  expect_equal(manual_num(res, "E2_RMSE"), 3.2452, tolerance = 1e-4)
  expect_equal(manual_num(res, "E2_MSS"), 1716.80842, tolerance = 1e-4)
  expect_equal(manual_num(res, "E2_RSS"), 726.651041, tolerance = 1e-4)
})

test_that("stepwise: sw synonym and single-variable parenthesized term equivalence", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sw, pr(.2): regress price mpg weight displ",
      'display "R2_1=" e(r2)',
      'display "RSS_1=" e(rss)',
      "stepwise, pr(.2): regress price (mpg) (weight) (displ)",
      'display "R2_2=" e(r2)',
      'display "RSS_2=" e(rss)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.7456\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5673\\s*>=\\s*0\\.2000,\\s*removing\\s+mpg")
  expect_manual_output_match(res, "F\\(1,\\s*72\\)\\s*=\\s*29\\.42")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.2901")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(2.044063, 0.3768341, 5.42, 0.000, 1.292857, 2.795268), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-6.707353, 1174.43, -0.01, 0.995, -2347.89, 2334.475), tol = 1e-2)
  expect_equal(manual_num(res, "R2_1"), manual_num(res, "R2_2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "RSS_1"), manual_num(res, "RSS_2"), tolerance = 1e-6)
})

test_that("stepwise: backward hierarchical, forward selection, and forward hierarchical", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) hierarchical: regress mpg weight displ gear turn headroom",
      "stepwise, pe(.2): regress mpg weight displ gear turn headroom price",
      "stepwise, pe(.2) hierarchical: regress mpg weight displ gear turn headroom"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Backward hierarchical removes from the last term backward.
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6608\\s*>=\\s*0\\.2000,\\s*removing\\s+headroom")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.4592\\s*>=\\s*0\\.2000,\\s*removing\\s+turn")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6876\\s*>=\\s*0\\.2000,\\s*removing\\s+gear_ratio")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5943\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")

  # Forward selection and forward hierarchical start from the empty model and add weight.
  expect_manual_output_match(res, "Wald\\s+test,\\s+begin\\s+with\\s+empty\\s+model:")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.0000\\s*<\\s*0\\.2000,\\s*adding\\s+weight")
  expect_manual_output_match(res, "F\\(1,\\s*72\\)\\s*=\\s*134\\.62")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0060087, 0.0005179, -11.60, 0.000, -0.0070411, -0.0049763), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(39.44028, 1.614003, 24.44, 0.000, 36.22283, 42.65774), tol = 1e-4)
})

test_that("stepwise: backward and forward stepwise with pr() and pe()", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) pe(.1): regress mpg weight displ gear turn headroom price",
      'display "BSW_DFM=" e(df_m)',
      "stepwise, pr(.2) pe(.1) forward: regress mpg weight displ gear turn headroom price",
      'display "FSW_DFM=" e(df_m)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5341\\s*>=\\s*0\\.2000,\\s*removing\\s+gear_ratio")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5276\\s*>=\\s*0\\.2000,\\s*removing\\s+headroom")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5427\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.3732\\s*>=\\s*0\\.2000,\\s*removing\\s+price")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.4532\\s*>=\\s*0\\.2000,\\s*removing\\s+turn")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.0000\\s*<\\s*0\\.1000,\\s*adding\\s+weight")
  expect_equal(manual_num(res, "BSW_DFM"), 1)
  expect_equal(manual_num(res, "FSW_DFM"), 1)
})

test_that("stepwise: lockterm1 keeps the first term", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) lockterm1: regress mpg headroom weight displ turn"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.5479\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.4610\\s*>=\\s*0\\.2000,\\s*removing\\s+turn")
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*66\\.59")
  expect_manual_row_approx(res, "^\\s*headroom\\s+", c(-0.2103507, 0.5467426, -0.38, 0.702, -1.300524, 0.8798231), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0058980, 0.0005951, -9.91, 0.000, -0.0070847, -0.0047113), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(39.73567, 1.79601, 22.12, 0.000, 36.15452, 43.31681), tol = 1e-4)
})

test_that("stepwise: logit, logistic, or option, and lr test", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): logit foreign (mpg weight) price length",
      "stepwise, pr(.2): logistic foreign (mpg weight) price length",
      "stepwise, pr(.2): logit foreign (mpg weight) price length, or",
      "stepwise, pr(.2) lr: logit foreign (mpg weight) price length"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6579\\s*>=\\s*0\\.2000,\\s*removing\\s+length")
  expect_manual_output_match(res, "LR\\s+test,\\s+begin\\s+with\\s+full\\s+model:")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6593\\s*>=\\s*0\\.2000,\\s*removing\\s+length")
  expect_manual_output_match(res, "LR\\s+chi2\\(3\\)\\s*=\\s*55\\.74")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-17\\.161893")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s*=\\s*0\\.6189")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-0.1210918, 0.0956855, -1.27, 0.206, -0.308632, 0.0664483), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0068497, 0.0019996, -3.43, 0.001, -0.0107688, -0.0029306), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*price\\s+", c(0.0009264, 0.0003074, 3.01, 0.003, 0.000324, 0.0015288), tol = 1e-4)
  # Odds ratios reported by logistic and logit, or.
  expect_manual_output_match(res, "Odds\\s+ratio")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(0.8859526, 0.0847728, -1.27, 0.206, 0.734451, 1.068706), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(0.9931737, 0.0019859, -3.43, 0.001, 0.9892889, 0.9970737), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*price\\s+", c(1.000927, 0.0003077, 3.01, 0.003, 1.000324, 1.00153), tol = 1e-4)
})

test_that("stepwise: constant estimation sample and e(sample) with missing values", {
  # Remarks (Estimation sample considerations): stepwise forms the estimation
  # sample from nonmissing values of ALL specified variables (rep78 has 5
  # missing values in auto.dta -> 69 obs) and holds it constant even after
  # rep78 is removed.
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress mpg weight rep78",
      'display "E_N=" e(N)',
      'display "E_R2=" e(r2)',
      'display "E_RMSE=" e(rmse)',
      "count if e(sample)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.2314\\s*>=\\s*0\\.2000,\\s*removing\\s+rep78")
  expect_equal(manual_num(res, "E_N"), 69)
  expect_equal(manual_num(res, "E_R2"), 0.6489, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 3.5021, tolerance = 1e-4)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*69")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0059601, 0.0005357, -11.13, 0.000), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(39.36118, 1.677939, 23.46, 0.000), tol = 1e-4)
  expect_manual_output_match(res, "^\\s*69\\s*$")
})

test_that("stepwise: redisplay with stepwise and underlying regress command", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress mpg weight displ headroom",
      "stepwise",
      "regress"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # All three outputs (initial run, `stepwise` redisplay, `regress` redisplay)
  # should display the full estimation table including the ANOVA header.
  obs_lines <- grep("Number\\s+of\\s+obs\\s*=\\s*74", res$lines, perl = TRUE)
  expect_equal(length(obs_lines), 3L, info = res$output)
})

test_that("stepwise: display options noci and nopvalues", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) noci: regress mpg weight displ headroom",
      'display "===NOPVAL==="',
      "stepwise, pr(.2) nopvalues: regress mpg weight displ headroom"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep <- grep("^===NOPVAL===$", res$lines)
  expect_true(length(sep) == 1L)
  noci_lines <- res$lines[seq_len(sep[[1]] - 1L)]
  nopval_lines <- res$lines[seq(sep[[1]] + 1L, length(res$lines))]
  expect_false(any(grepl("\\[95%\\s+conf\\.\\s+interval\\]", noci_lines, perl = TRUE)), info = res$output)
  expect_false(any(grepl("P>\\|t\\|", nopval_lines, perl = TRUE)), info = res$output)
})

test_that("stepwise: Quick start i.rep78 selects individual indicators vs (i.rep78) as a group", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress mpg weight displ i.rep78",
      'display "===GROUPED==="',
      "stepwise, pr(.2): regress mpg weight displ (i.rep78)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep <- grep("^===GROUPED===$", res$lines)
  expect_true(length(sep) == 1L)
  ind_lines <- res$lines[seq_len(sep[[1]] - 1L)]
  grp_lines <- res$lines[seq(sep[[1]] + 1L, length(res$lines))]
  # Without parentheses, Stata considers individual indicators of rep78 (e.g. 2.rep78, 3.rep78, ...).
  expect_true(any(grepl("removing\\s+[2-5]\\.rep78", ind_lines, perl = TRUE)), info = res$output)
  # With parentheses, Stata considers the indicator set as a single term.
  expect_true(any(grepl("removing\\s+.*rep78", grp_lines, perl = TRUE)), info = res$output)
})
