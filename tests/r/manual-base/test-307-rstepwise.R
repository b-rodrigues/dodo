# Stata 19 Base Reference Manual — stepwise
# https://www.stata.com/manuals/rstepwise.pdf
#
# Covers:
# - Example 1 (auto.dta: single and grouped terms, printed tables, stored e())
# - Remarks pp. 4-6 (single vs grouped terms, backward/forward/hierarchical
#   search logic on y1 x1 x2 d1 d2 d3 x4 x5)
# - Remarks p. 8 (stepwise & sw synonym, parenthesized single-variable
#   equivalence, hierarchical varlist range (r1-r4), logit/logistic/or/lr,
#   lockterm1 [manual template ends with `...`, instantiated with sex weight],
#   stepwise and underlying logistic/regress redisplay)
# - Remarks pp. 8-9 (constant estimation sample with missing values, e(sample)
#   recreation via logistic and summarize, lock abbreviation)
# - Remarks p. 9 (estimability notes for collinear variables and factor
#   variables; separation/one-way causation in logistic)
# - Options p. 3 (noci, nopvalues, cformat/pformat, syntax errors for missing
#   pr()/pe() and forward without both pr() and pe())
# - Quick start p. 2 (i.rep78 vs (i.rep78))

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

  # Manual Example 1, part 1: individual terms (p. 4).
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

  # Manual Example 1, part 2: grouped term (displ gear) (p. 5).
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

test_that("stepwise: exact stepwise, sw synonym, and parenthesized equivalence", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress price mpg weight displ",
      'display "R2_1=" e(r2)',
      'display "RSS_1=" e(rss)',
      "stepwise, pr(.2): regress price (mpg) (weight) (displ)",
      'display "R2_2=" e(r2)',
      'display "RSS_2=" e(rss)',
      "sw, pr(.2): regress price mpg weight displ",
      'display "R2_3=" e(r2)',
      'display "RSS_3=" e(rss)'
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
  expect_equal(manual_num(res, "R2_1"), manual_num(res, "R2_3"), tolerance = 1e-10)
  expect_equal(manual_num(res, "RSS_1"), manual_num(res, "RSS_3"), tolerance = 1e-6)
})

test_that("stepwise: Remarks pp. 4-6 single vs grouped terms and search logic", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 120",
      "set seed 2025",
      "gen double x1 = rnormal()",
      "gen double x2 = rnormal()",
      "gen double d1 = (runiform() < 0.5)",
      "gen double d2 = (runiform() < 0.5)",
      "gen double d3 = (runiform() < 0.5)",
      "gen double x4 = rnormal()",
      "gen double x5 = rnormal()",
      "gen double y1 = 1 + 1.5*x1 + 0.05*x2 + 0.6*d1 + 0.05*d2 + 0.02*d3 + 0.03*x4 + 0.02*x5 + rnormal()",
      "stepwise, pr(.10): regress y1 x1 x2 d1 d2 d3 x4 x5",
      'display "S1_SW=" e(stepwise)',
      'display "S1_N=" e(N)',
      'display "S1_DFM=" e(df_m)',
      'display "S1_R2=" e(r2)',
      'display "===S2==="',
      "stepwise, pr(.10): regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      'display "S2_N=" e(N)',
      'display "S2_DFM=" e(df_m)',
      'display "S2_R2=" e(r2)',
      'display "===S3==="',
      "stepwise, pr(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      'display "S3_DFM=" e(df_m)',
      'display "S3_R2=" e(r2)',
      'display "===S4==="',
      "stepwise, pr(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      'display "S4_DFM=" e(df_m)',
      'display "S4_R2=" e(r2)',
      'display "===S5==="',
      "stepwise, pe(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      'display "S5_DFM=" e(df_m)',
      'display "S5_R2=" e(r2)',
      'display "===S6==="',
      "stepwise, pe(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      'display "S6_DFM=" e(df_m)',
      'display "S6_R2=" e(r2)',
      "regress y1 x1 x2 d1 d2 d3 x4 x5",
      'display "FULL_R2=" e(r2)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "S1_SW"), "stepwise")
  expect_equal(manual_num(res, "S1_N"), 120)
  expect_equal(manual_num(res, "S2_N"), 120)

  # Full model has 7 df; grouped backward/forward models preserve (d1 d2 d3) and (x4 x5) as units.
  s1 <- grep("^===S2===$", res$lines)
  s2 <- grep("^===S3===$", res$lines)
  s3 <- grep("^===S4===$", res$lines)
  s4 <- grep("^===S5===$", res$lines)
  s5 <- grep("^===S6===$", res$lines)
  blk1 <- res$lines[seq_len(s1 - 1L)]
  blk2 <- res$lines[seq(s1 + 1L, s2 - 1L)]
  blk5 <- res$lines[seq(s4 + 1L, s5 - 1L)]
  blk6 <- res$lines[seq(s5 + 1L, length(res$lines))]

  # Individual terms drop variables one by one; grouped terms never drop a single member of (d1 d2 d3) or (x4 x5).
  expect_true(any(grepl("Wald test, begin with full model:", blk1)))
  expect_true(any(grepl("Wald test, begin with full model:", blk2)))
  expect_false(any(grepl("removing\\s+(d1|d2|d3|x4|x5)\\s*$", blk2, perl = TRUE)))
  expect_true(manual_num(res, "S1_DFM") < manual_num(res, "S2_DFM"))
  expect_equal(manual_num(res, "S3_DFM"), 7)
  expect_equal(manual_num(res, "S3_R2"), manual_num(res, "FULL_R2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "S4_DFM"), 7)
  expect_equal(manual_num(res, "S4_R2"), manual_num(res, "FULL_R2"), tolerance = 1e-10)
  # Forward selection starts with the empty model and adds terms with p < 0.20.
  expect_true(any(grepl("Wald test, begin with empty model:", blk5)))
  expect_true(any(grepl("Wald test, begin with empty model:", blk6)))
  expect_true(any(grepl("adding\\s+x1", blk5)))
  expect_true(any(grepl("adding\\s+x1", blk6)))
  # Forward hierarchical adds strictly in listed order (x1, x2, d1 d2 d3, x4 x5),
  # whereas non-hierarchical forward adds in significance order (x1, d1 d2 d3, x4 x5, x2).
  idx_s5_x2 <- grep("adding\\s+x2", blk5)[1]
  idx_s5_d <- grep("adding\\s+d1\\s+d2\\s+d3", blk5)[1]
  idx_s6_x2 <- grep("adding\\s+x2", blk6)[1]
  idx_s6_d <- grep("adding\\s+d1\\s+d2\\s+d3", blk6)[1]
  expect_true(is.finite(idx_s5_d) && is.finite(idx_s5_x2) && idx_s5_d < idx_s5_x2, info = res$output)
  expect_true(is.finite(idx_s6_x2) && is.finite(idx_s6_d) && idx_s6_x2 < idx_s6_d, info = res$output)
  expect_equal(manual_num(res, "S5_DFM"), 7)
  expect_equal(manual_num(res, "S6_DFM"), 7)
  expect_equal(manual_num(res, "S5_R2"), manual_num(res, "FULL_R2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "S6_R2"), manual_num(res, "FULL_R2"), tolerance = 1e-10)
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

test_that("stepwise: Remarks p. 8 hierarchical range terms (r1-r4)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gen double r1 = rep78 == 1",
      "gen double r2 = rep78 == 2",
      "gen double r3 = rep78 == 3",
      "gen double r4 = rep78 == 4",
      "stepwise, pr(.2) hierarchical: regress price mpg weight displ (r1-r4)",
      'display "H1_DFM=" e(df_m)',
      'display "H1_R2=" e(r2)',
      'display "H1_RSS=" e(rss)',
      "stepwise, pr(.2) hierarchical: regress price (mpg) (weight) (displ) (r1-r4)",
      'display "H2_DFM=" e(df_m)',
      'display "H2_R2=" e(r2)',
      'display "H2_RSS=" e(rss)',
      "stepwise, pr(.2) hierarchical: regress price mpg (weight displ) (r1-r4)",
      'display "H3_DFM=" e(df_m)',
      'display "H3_R2=" e(r2)',
      'display "H3_RSS=" e(rss)',
      "regress price mpg weight displ r1 r2 r3 r4",
      'display "REF_DFM=" e(df_m)',
      'display "REF_R2=" e(r2)',
      'display "REF_RSS=" e(rss)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # The three hierarchical specifications keep (r1-r4) because its joint p < 0.20, matching full OLS.
  expect_equal(manual_num(res, "H1_DFM"), manual_num(res, "REF_DFM"))
  expect_equal(manual_num(res, "H2_DFM"), manual_num(res, "REF_DFM"))
  expect_equal(manual_num(res, "H3_DFM"), manual_num(res, "REF_DFM"))
  expect_equal(manual_num(res, "H1_R2"), manual_num(res, "REF_R2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "H2_R2"), manual_num(res, "REF_R2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "H3_R2"), manual_num(res, "REF_R2"), tolerance = 1e-10)
  expect_equal(manual_num(res, "H1_RSS"), manual_num(res, "REF_RSS"), tolerance = 1e-4)
  expect_equal(manual_num(res, "H2_RSS"), manual_num(res, "REF_RSS"), tolerance = 1e-4)
  expect_equal(manual_num(res, "H3_RSS"), manual_num(res, "REF_RSS"), tolerance = 1e-4)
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

test_that("stepwise: lockterm1 and lock abbreviation keep the first term", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) lockterm1: regress mpg headroom weight displ turn",
      'display "L1_R2=" e(r2)',
      "stepwise, pr(.2) lock: regress mpg headroom weight displ turn",
      'display "L2_R2=" e(r2)'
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
  expect_equal(manual_num(res, "L1_R2"), manual_num(res, "L2_R2"), tolerance = 1e-10)
})

test_that("stepwise: logit, logistic, or option, lr test, and Remarks p. 8 forms", {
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

  # Exact Remarks p. 8 logit/logistic/or/lockterm1 command forms (synthetic data).
  # Note: manual line `stepwise, pr(.2) lockterm1: logistic outcome (treated1 treated2) ...`
  # uses an ellipsis placeholder; instantiated here with `sex weight`.
  res2 <- run_manual_example(
    c(
      "clear",
      "set obs 120",
      "set seed 31415",
      "gen double sex = (runiform() < 0.5)",
      "gen double weight = rnormal()",
      "gen double treated1 = (runiform() < 0.5)",
      "gen double treated2 = (runiform() < 0.5)",
      "gen outcome = (runiform() < invlogit(-0.1 + 0.8*sex + 0.7*weight + 0.05*treated1 + 0.05*treated2))",
      "stepwise, pr(.2): logit outcome (sex weight) treated1 treated2",
      'display "LG1_LL=" e(ll)',
      'display "LG1_DFM=" e(df_m)',
      'display "LG1_N=" e(N)',
      "stepwise, pr(.2): logistic outcome (sex weight) treated1 treated2",
      'display "LG2_LL=" e(ll)',
      'display "LG2_DFM=" e(df_m)',
      'display "LG2_N=" e(N)',
      "stepwise, pr(.2): logit outcome (sex weight) treated1 treated2, or",
      'display "LG3_LL=" e(ll)',
      'display "LG3_DFM=" e(df_m)',
      'display "LG3_N=" e(N)',
      "stepwise, pr(.2) lockterm1: logistic outcome (treated1 treated2) sex weight",
      'display "LG4_DFM=" e(df_m)',
      'display "LG4_N=" e(N)'
    )
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(manual_num(res2, "LG1_LL"), manual_num(res2, "LG2_LL"), tolerance = 1e-10)
  expect_equal(manual_num(res2, "LG1_LL"), manual_num(res2, "LG3_LL"), tolerance = 1e-10)
  expect_equal(manual_num(res2, "LG1_DFM"), manual_num(res2, "LG2_DFM"))
  expect_equal(manual_num(res2, "LG1_DFM"), manual_num(res2, "LG3_DFM"))
  expect_equal(manual_num(res2, "LG4_DFM"), 4)
})

test_that("stepwise: redisplay with stepwise and underlying logistic command", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): logistic foreign (mpg weight) price length",
      'display "===STEPWISE_REDISPLAY==="',
      "stepwise",
      'display "===LOGISTIC_REDISPLAY==="',
      "logistic"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  s1 <- grep("^===STEPWISE_REDISPLAY===$", res$lines)
  s2 <- grep("^===LOGISTIC_REDISPLAY===$", res$lines)
  expect_true(length(s1) == 1L && length(s2) == 1L)
  sw_lines <- res$lines[seq(s1 + 1L, s2 - 1L)]
  lg_lines <- res$lines[seq(s2 + 1L, length(res$lines))]

  # Both `stepwise` and `logistic` redisplay must emit the full logistic odds-ratio table
  # including LR chi2(3) and Prob > chi2 (manual p. 8).
  expect_true(any(grepl("Odds\\s+ratio", sw_lines, perl = TRUE)), info = res$output)
  expect_true(any(grepl("LR\\s+chi2\\(3\\)\\s*=\\s*55\\.74", sw_lines, perl = TRUE)), info = res$output)
  expect_true(any(grepl("LR\\s+chi2\\(3\\)\\s*=\\s*55\\.74", lg_lines, perl = TRUE)), info = res$output)
  expect_true(any(grepl("Prob\\s+>\\s+chi2\\s*=\\s*0\\.0000", lg_lines, perl = TRUE)), info = res$output)
})

test_that("stepwise: constant estimation sample and e(sample) with missing values", {
  # Remarks (Estimation sample considerations, pp. 8-9): stepwise forms the estimation
  # sample from nonmissing values of ALL specified variables (rep78 has 5 missing values
  # in auto.dta -> 69 obs) and holds it constant even after rep78 is removed.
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

  # Exact Remarks pp. 8-9 commands on synthetic missing-value datasets.
  res2 <- run_manual_example(
    c(
      "clear",
      "set obs 100",
      "set seed 42",
      "gen double sk = rnormal()",
      "gen double edul = rnormal()",
      "gen double sval = cond(_n <= 50, ., rnormal())",
      "gen double amount = 2 + 1.2*sk + 0.8*edul + 0.01*cond(missing(sval), 0, sval) + rnormal()",
      "stepwise, pr(.2) hierarchical: regress amount sk edul sval",
      'display "MISS_N=" e(N)',
      "count if e(sample)",
      "clear",
      "set obs 160",
      "set seed 99",
      "gen double x1 = rnormal()",
      "gen double x2 = rnormal()",
      "gen double x3 = rnormal()",
      "gen double x4 = rnormal()",
      "gen double x5 = rnormal()",
      "gen double x6 = rnormal()",
      "gen double x7 = rnormal()",
      "gen double xb = -0.2 + 0.9*x1 + 0.05*x2 + 0.05*x3 + 0.05*x4 + 0.7*x5 + 0.6*x6 + 0.6*x7",
      "gen outcome = (runiform() < invlogit(xb))",
      "replace x3 = . if _n <= 10",
      "stepwise, pr(.2) pe(.10): logistic outcome x1 x2 (x3 x4) (x5 x6 x7)",
      'display "SWL_N=" e(N)',
      'display "SWL_LL=" e(ll)',
      'display "SWL_DFM=" e(df_m)',
      "logistic outcome x1 x5 x6 x7 if e(sample)",
      'display "RE_N=" e(N)',
      'display "RE_LL=" e(ll)',
      'display "RE_DFM=" e(df_m)',
      "summarize x1 x5 x6 x7 if e(sample)",
      "stepwise, lock pr(.2): logistic outcome (x1 x2) (x3 x4) (x5 x6 x7)",
      'display "LOCK_N=" e(N)',
      'display "LOCK_DFM=" e(df_m)'
    )
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(manual_num(res2, "MISS_N"), 50)
  expect_manual_output_match(res2, "^\\s*50\\s*$")
  expect_equal(manual_num(res2, "SWL_N"), 150)
  expect_equal(manual_num(res2, "RE_N"), 150)
  expect_equal(manual_num(res2, "SWL_DFM"), 6)
  expect_equal(manual_num(res2, "RE_DFM"), 4)
  expect_true(manual_num(res2, "RE_LL") <= manual_num(res2, "SWL_LL"))
  expect_manual_output_match(res2, "x1\\s+150\\s+")
  expect_manual_output_match(res2, "x5\\s+150\\s+")
  expect_manual_output_match(res2, "x6\\s+150\\s+")
  expect_manual_output_match(res2, "x7\\s+150\\s+")
  expect_equal(manual_num(res2, "LOCK_N"), 150)
  expect_equal(manual_num(res2, "LOCK_DFM"), 7)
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

test_that("stepwise: display options noci, nopvalues, cformat, and pformat", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2) noci: regress mpg weight displ headroom",
      'display "===NOPVAL==="',
      "stepwise, pr(.2) nopvalues: regress mpg weight displ headroom",
      'display "===FMT==="',
      "stepwise, pr(.2) cformat(%9.4f) pformat(%5.4f): regress mpg weight displ headroom"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep1 <- grep("^===NOPVAL===$", res$lines)
  sep2 <- grep("^===FMT===$", res$lines)
  expect_true(length(sep1) == 1L && length(sep2) == 1L)
  noci_lines <- res$lines[seq_len(sep1[[1]] - 1L)]
  nopval_lines <- res$lines[seq(sep1[[1]] + 1L, sep2[[1]] - 1L)]
  fmt_lines <- res$lines[seq(sep2[[1]] + 1L, length(res$lines))]
  expect_false(any(grepl("\\[95%\\s+conf\\.\\s+interval\\]", noci_lines, perl = TRUE)), info = res$output)
  expect_false(any(grepl("P>\\|t\\|", nopval_lines, perl = TRUE)), info = res$output)
  expect_true(any(grepl("weight\\s+-0\\.0060\\s+", fmt_lines, perl = TRUE)), info = res$output)
  expect_true(any(grepl("-11\\.60\\s+0\\.0000", fmt_lines, perl = TRUE)), info = res$output)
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

test_that("stepwise: Remarks p. 9 estimability notes for collinearity and factor variables", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 80",
      "set seed 77",
      "gen double x1 = rnormal()",
      "gen double x2 = rnormal()",
      "gen double x3 = x2",
      "gen double x4 = rnormal()",
      "gen int a = mod(_n, 3) + 1",
      "gen double y = 1 + 1.5*x1 + 0.8*x2 + 0.05*x4 + 0.7*(a == 2) + rnormal()",
      "stepwise, pr(.2): regress y x1 x2 x3 x4",
      'display "===FAC==="',
      "stepwise, pr(.2): regress y x1 x2 i.a"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep <- grep("^===FAC===$", res$lines)
  expect_true(length(sep) == 1L)
  col_lines <- res$lines[seq_len(sep[[1]] - 1L)]
  fac_lines <- res$lines[seq(sep[[1]] + 1L, length(res$lines))]
  expect_true(
    any(grepl("note:\\s+x[23]\\s+omitted\\s+because\\s+of\\s+estimability\\.", col_lines, perl = TRUE)),
    info = res$output
  )
  expect_true(
    any(grepl("note:\\s+1b\\.a\\s+omitted\\s+because\\s+of\\s+estimability\\.", fac_lines, perl = TRUE)),
    info = res$output
  )
})

test_that("stepwise: Remarks p. 9 one-way causation / separation in logistic", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 40",
      "set seed 12345",
      "gen double x1 = rnormal()",
      "gen double x2 = rnormal()",
      "gen double x3 = rnormal()",
      "gen d1 = (_n > 30)",
      "gen outcome = cond(d1 == 1, 1, runiform() < 0.5)",
      "capture noisily stepwise, pr(.2): logistic outcome (x1 x2 x3) d1",
      'display "SW_SEP_RC=" _rc',
      "capture noisily logistic outcome x1 x2 x3 d1",
      'display "LG_SEP_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SW_SEP_RC"), 0)
  expect_manual_output_match(res, "note:\\s+d1\\s+omitted\\s+because\\s+of\\s+estimability\\.")
  expect_manual_output_match(res, "note:\\s+10\\s+obs\\s+omitted\\s+because\\s+of\\s+estimability\\.")
})

test_that("stepwise: option validation errors (p. 3)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "capture noisily stepwise: regress mpg weight displ",
      'display "NOPRPE_RC=" _rc',
      "capture noisily stepwise, pr(.2) forward: regress mpg weight displ",
      'display "PR_FWD_RC=" _rc',
      "capture noisily stepwise, pe(.2) forward: regress mpg weight displ",
      'display "PE_FWD_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NOPRPE_RC"), 198)
  expect_equal(manual_num(res, "PR_FWD_RC"), 198)
  expect_equal(manual_num(res, "PE_FWD_RC"), 198)
})
