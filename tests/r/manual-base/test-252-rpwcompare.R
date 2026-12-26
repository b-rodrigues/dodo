# Stata 19 Base Reference Manual — pwcompare
# https://www.stata.com/manuals/rpwcompare.pdf
#
# Full coverage of runnable manual examples:
#   One-way model (yield.dta):
#     regress yield i.fertilizer
#     pwcompare fertilizer, cimargins
#     pwcompare fertilizer
#     pwcompare fertilizer, effects sort
#     pwcompare fertilizer, groups sort
#     contrast fertilizer
#   Tukey's HSD (yield.dta):
#     pwcompare fertilizer, effects sort mcompare(tukey)
#     pwcompare i(2/5).fertilizer, effects sort mcompare(tukey)
#   Dunnett's method (yield.dta):
#     pwcompare fertilizer, effects mcompare(dunnett)
#     pwcompare b5.fertilizer, effects sort mcompare(dunnett)
#   Two-way model (yield.dta):
#     regress yield fertilizer##irrigation
#     pwcompare fertilizer#irrigation, sort groups mcompare(tukey)
#     pwmean yield, over(fertilizer irrigation) sort group mcompare(tukey)
#     pwcompare fertilizer, sort effects mcompare(tukey)
#   Slopes (yield.dta):
#     regress yield fertilizer##c.N03_N
#     pwcompare fertilizer#c.N03_N, pveffects sort mcompare(scheffe)
#   Nonlinear models (hospital.dta):
#     logit satisfied i.hospital
#     pwcompare hospital, cimargins
#     pwcompare hospital, effects mcompare(bonferroni)
#     pwcompare hospital, effects mcompare(bonferroni) or
#   Multiple equations (jaw.dta):
#     mvreg y1 y2 y3 = i.fracture
#     pwcompare fracture, mcompare(bonferroni)
#     pwcompare fracture, equation(y2) mcompare(bonferroni)
#     pwcompare _eqns, mcompare(bonferroni)
#   Unbalanced data (cholesterol3.dta):
#     anova chol race##agegrp
#     pwcompare race, asobserved mcompare(sidak)
#   Empty cells (cholesterol2.dta):
#     tabulate race agegrp
#     anova chol race##agegrp
#     pwcompare race, emptycells(reweight)
#   Stored results with post (yield.dta):
#     pwcompare fertilizer, post

test_that("pwcompare: one-way model cimargins, cieffects, effects, groups, contrast (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield i.fertilizer",
      "pwcompare fertilizer, cimargins",
      "pwcompare fertilizer",
      'display "R_CMD=" r(cmd)',
      'display "R_EST=" r(est_cmd)',
      'display "R_DFR=" r(df_r)',
      'display "R_KTERMS=" r(k_terms)',
      'display "R_LEVEL=" r(level)',
      'display "R_BAL=" r(balanced)',
      'display "R_MM=" r(margin_method)',
      'display "R_MC=" r(mcmethod_vs)',
      'display "R_EMPTY=" r(emptycells)',
      'display "R_BC=" colsof(r(b))',
      'display "R_VR=" rowsof(r(V))',
      'display "R_ERRC=" colsof(r(error))',
      'display "R_TR=" rowsof(r(table))',
      'display "R_TC=" colsof(r(table))',
      'display "R_MR=" rowsof(r(M))',
      'display "R_MCOLS=" colsof(r(M))',
      'display "R_BVSC=" colsof(r(b_vs))',
      'display "R_VVSR=" rowsof(r(V_vs))',
      'display "R_ERRVSC=" colsof(r(error_vs))',
      'display "R_TVSR=" rowsof(r(table_vs))',
      'display "R_TVSC=" colsof(r(table_vs))',
      'display "R_LR=" rowsof(r(L))',
      'display "R_LC=" colsof(r(L))',
      'display "R_B1=" %10.5f el(r(b),1,1)',
      'display "R_B5=" %10.5f el(r(b),1,5)',
      'display "R_BVS1=" %10.5f el(r(b_vs),1,1)',
      'display "R_BVS10=" %10.6f el(r(b_vs),1,10)',
      "pwcompare fertilizer, effects sort",
      "pwcompare fertilizer, groups sort",
      'display "G_K=" el(r(k_groups),1,1)',
      'display "G1=" r(groups1)',
      'display "G2=" r(groups2)',
      'display "G3=" r(groups3)',
      'display "G4=" r(groups4)',
      'display "G5=" r(groups5)',
      "contrast fertilizer"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # regress header & coefficients
  expect_manual_output_match(res, "Number of obs\\s*=\\s*200")
  expect_manual_output_match(res, "F\\(4,\\s*195\\)\\s*=\\s*5\\.33")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0004")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.0986")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.0801")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*7\\.1107")
  expect_manual_row_approx(
    res, "^\\s*10-08-22\\s+",
    c(3.62272, 1.589997, 2.28, 0.024, 0.4869212, 6.758518),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "reg 10-08-22"
  )
  expect_manual_row_approx(
    res, "^\\s*16-04-08\\s+",
    c(0.4906299, 1.589997, 0.31, 0.758, -2.645169, 3.626428),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "reg 16-04-08"
  )
  expect_manual_row_approx(
    res, "^\\s*18-24-06\\s+",
    c(4.922803, 1.589997, 3.10, 0.002, 1.787005, 8.058602),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "reg 18-24-06"
  )
  expect_manual_row_approx(
    res, "^\\s*29-03-04\\s+",
    c(-1.238328, 1.589997, -0.78, 0.437, -4.374127, 1.89747),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-5), label = "reg 29-03-04"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(41.36243, 1.124298, 36.79, 0.000, 39.14509, 43.57977),
    tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-5, 1e-5), label = "reg _cons"
  )

  # pwcompare cimargins — all 5 rows
  expect_manual_output_match(res, "Pairwise comparisons of marginal linear predictions")
  expect_manual_output_match(res, "Margins:\\s+asbalanced")
  expect_manual_row_approx(res, "^\\s*10-10-10\\s+", c(41.36243, 1.124298, 39.14509, 43.57977), tol = c(1e-5, 1e-6, 1e-5, 1e-5), label = "cim 10-10-10")
  expect_manual_row_approx(res, "^\\s*10-08-22\\s+", c(44.98515, 1.124298, 42.7678, 47.20249), tol = c(1e-5, 1e-6, 1e-4, 1e-5), label = "cim 10-08-22")
  expect_manual_row_approx(res, "^\\s*16-04-08\\s+", c(41.85306, 1.124298, 39.63571, 44.0704), tol = c(1e-5, 1e-6, 1e-5, 1e-4), label = "cim 16-04-08")
  expect_manual_row_approx(res, "^\\s*18-24-06\\s+", c(46.28523, 1.124298, 44.06789, 48.50258), tol = c(1e-5, 1e-6, 1e-5, 1e-5), label = "cim 18-24-06")
  expect_manual_row_approx(res, "^\\s*29-03-04\\s+", c(40.1241, 1.124298, 37.90676, 42.34145), tol = c(1e-4, 1e-6, 1e-5, 1e-5), label = "cim 29-03-04")

  # pwcompare default (cieffects) — all 10 rows
  expect_manual_row_approx(res, "^\\s*10-08-22 vs 10-10-10\\s+", c(3.62272, 1.589997, 0.4869212, 6.758518), tol = c(1e-5, 1e-6, 1e-6, 1e-6), label = "vs 1")
  expect_manual_row_approx(res, "^\\s*16-04-08 vs 10-10-10\\s+", c(0.4906299, 1.589997, -2.645169, 3.626428), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 2")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 10-10-10\\s+", c(4.922803, 1.589997, 1.787005, 8.058602), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 3")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 10-10-10\\s+", c(-1.238328, 1.589997, -4.374127, 1.89747), tol = c(1e-6, 1e-6, 1e-6, 1e-5), label = "vs 4")
  expect_manual_row_approx(res, "^\\s*16-04-08 vs 10-08-22\\s+", c(-3.13209, 1.589997, -6.267889, 0.0037086), tol = c(1e-5, 1e-6, 1e-6, 1e-6), label = "vs 5")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 10-08-22\\s+", c(1.300083, 1.589997, -1.835715, 4.435882), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 6")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 10-08-22\\s+", c(-4.861048, 1.589997, -7.996847, -1.725249), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 7")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 16-04-08\\s+", c(4.432173, 1.589997, 1.296375, 7.567972), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 8")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 16-04-08\\s+", c(-1.728958, 1.589997, -4.864757, 1.406841), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "vs 9")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 18-24-06\\s+", c(-6.161132, 1.589997, -9.29693, -3.025333), tol = c(1e-6, 1e-6, 1e-5, 1e-6), label = "vs 10")

  # Stored r() results
  expect_identical(manual_tag(res, "R_CMD"), "pwcompare")
  expect_identical(manual_tag(res, "R_EST"), "regress")
  expect_equal(manual_num(res, "R_DFR"), 195)
  expect_equal(manual_num(res, "R_KTERMS"), 1)
  expect_equal(manual_num(res, "R_LEVEL"), 95)
  expect_equal(manual_num(res, "R_BAL"), 1)
  expect_identical(manual_tag(res, "R_MM"), "asbalanced")
  expect_identical(manual_tag(res, "R_MC"), "noadjust")
  expect_equal(manual_num(res, "R_BC"), 5)
  expect_equal(manual_num(res, "R_VR"), 5)
  expect_equal(manual_num(res, "R_ERRC"), 5)
  expect_equal(manual_num(res, "R_TR"), 9)
  expect_equal(manual_num(res, "R_TC"), 5)
  expect_equal(manual_num(res, "R_MR"), 5)
  expect_equal(manual_num(res, "R_MCOLS"), 5)
  expect_equal(manual_num(res, "R_BVSC"), 10)
  expect_equal(manual_num(res, "R_VVSR"), 10)
  expect_equal(manual_num(res, "R_ERRVSC"), 10)
  expect_equal(manual_num(res, "R_TVSR"), 9)
  expect_equal(manual_num(res, "R_TVSC"), 10)
  expect_equal(manual_num(res, "R_LR"), 10)
  expect_equal(manual_num(res, "R_LC"), 5)
  expect_equal(manual_num(res, "R_B1"), 41.36243, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_B5"), 40.12410, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_BVS1"), 3.62272, tolerance = 1e-5)
  expect_equal(manual_num(res, "R_BVS10"), -6.161132, tolerance = 1e-6)

  # pwcompare effects sort — all 10 rows
  eff_rows <- list(
    c(-6.161132, 1.589997, -3.87, 0.000, -9.29693, -3.025333),
    c(-4.861048, 1.589997, -3.06, 0.003, -7.996847, -1.725249),
    c(-3.13209, 1.589997, -1.97, 0.050, -6.267889, 0.0037086),
    c(-1.728958, 1.589997, -1.09, 0.278, -4.864757, 1.406841),
    c(-1.238328, 1.589997, -0.78, 0.437, -4.374127, 1.89747),
    c(0.4906299, 1.589997, 0.31, 0.758, -2.645169, 3.626428),
    c(1.300083, 1.589997, 0.82, 0.415, -1.835715, 4.435882),
    c(3.62272, 1.589997, 2.28, 0.024, 0.4869212, 6.758518),
    c(4.432173, 1.589997, 2.79, 0.006, 1.296375, 7.567972),
    c(4.922803, 1.589997, 3.10, 0.002, 1.787005, 8.058602)
  )
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-3\\.87\\s+0\\.000\\s+-9\\.29693\\s+-3\\.025333")
  expect_manual_output_match(res, "10-08-22\\s+-4\\.861048\\s+1\\.589997\\s+-3\\.06\\s+0\\.003\\s+-7\\.996847\\s+-1\\.725249")
  expect_manual_output_match(res, "10-08-22\\s+-3\\.13209\\s+1\\.589997\\s+-1\\.97\\s+0\\.050\\s+-6\\.267889\\s+\\.0037086")
  expect_manual_output_match(res, "16-04-08\\s+-1\\.728958\\s+1\\.589997\\s+-1\\.09\\s+0\\.278\\s+-4\\.864757\\s+1\\.406841")
  expect_manual_output_match(res, "10-10-10\\s+-1\\.238328\\s+1\\.589997\\s+-0\\.78\\s+0\\.437\\s+-4\\.374127\\s+1\\.89747")
  expect_manual_output_match(res, "10-10-10\\s+\\.4906299\\s+1\\.589997\\s+0\\.31\\s+0\\.758\\s+-2\\.645169\\s+3\\.626428")
  expect_manual_output_match(res, "10-08-22\\s+1\\.300083\\s+1\\.589997\\s+0\\.82\\s+0\\.415\\s+-1\\.835715\\s+4\\.435882")
  expect_manual_output_match(res, "10-10-10\\s+3\\.62272\\s+1\\.589997\\s+2\\.28\\s+0\\.024\\s+\\.4869212\\s+6\\.758518")
  expect_manual_output_match(res, "16-04-08\\s+4\\.432173\\s+1\\.589997\\s+2\\.79\\s+0\\.006\\s+1\\.296375\\s+7\\.567972")
  expect_manual_output_match(res, "10-10-10\\s+4\\.922803\\s+1\\.589997\\s+3\\.10\\s+0\\.002\\s+1\\.787005\\s+8\\.058602")

  # pwcompare groups sort — all 5 rows + footnote + r(groups#)
  expect_manual_output_match(res, "29-03-04\\s+40\\.1241\\s+1\\.124298\\s+A\\b")
  expect_manual_output_match(res, "10-10-10\\s+41\\.36243\\s+1\\.124298\\s+A\\b")
  expect_manual_output_match(res, "16-04-08\\s+41\\.85306\\s+1\\.124298\\s+AB\\b")
  expect_manual_output_match(res, "10-08-22\\s+44\\.98515\\s+1\\.124298\\s+BC\\b")
  expect_manual_output_match(res, "18-24-06\\s+46\\.28523\\s+1\\.124298\\s+C\\b")
  expect_manual_output_match(res, "Margins sharing a letter in the group label")
  expect_equal(manual_num(res, "G_K"), 3)
  expect_identical(manual_tag(res, "G1"), "A")
  expect_identical(manual_tag(res, "G2"), "BC")
  expect_identical(manual_tag(res, "G3"), "AB")
  expect_identical(manual_tag(res, "G4"), "C")
  expect_identical(manual_tag(res, "G5"), "A")

  # contrast fertilizer (Fisher's protected LSD joint test, p. 13)
  expect_manual_output_match(res, "fertilizer\\s+4\\s+5\\.33\\s+0\\.0004")
  expect_manual_output_match(res, "Denominator\\s+195")
})

test_that("pwcompare: Tukey HSD full and subset (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield i.fertilizer",
      "pwcompare fertilizer, effects sort mcompare(tukey)",
      'display "TK_MC=" r(mcmethod_vs)',
      "pwcompare i(2/5).fertilizer, effects sort mcompare(tukey)"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "TK_MC"), "tukey")

  # Full 10 comparisons
  expect_manual_output_match(res, "fertilizer\\s+10")
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-3\\.87\\s+0\\.001\\s+-10\\.53914\\s+-1\\.78312")
  expect_manual_output_match(res, "10-08-22\\s+-4\\.861048\\s+1\\.589997\\s+-3\\.06\\s+0\\.021\\s+-9\\.239059\\s+-\\.4830368")
  expect_manual_output_match(res, "10-08-22\\s+-3\\.13209\\s+1\\.589997\\s+-1\\.97\\s+0\\.285\\s+-7\\.510101\\s+1\\.245921")
  expect_manual_output_match(res, "16-04-08\\s+-1\\.728958\\s+1\\.589997\\s+-1\\.09\\s+0\\.813\\s+-6\\.106969\\s+2\\.649053")
  expect_manual_output_match(res, "10-10-10\\s+-1\\.238328\\s+1\\.589997\\s+-0\\.78\\s+0\\.936\\s+-5\\.616339\\s+3\\.139683")
  expect_manual_output_match(res, "10-10-10\\s+\\.4906299\\s+1\\.589997\\s+0\\.31\\s+0\\.998\\s+-3\\.887381\\s+4\\.868641")
  expect_manual_output_match(res, "10-08-22\\s+1\\.300083\\s+1\\.589997\\s+0\\.82\\s+0\\.925\\s+-3\\.077928\\s+5\\.678095")
  expect_manual_output_match(res, "10-10-10\\s+3\\.62272\\s+1\\.589997\\s+2\\.28\\s+0\\.156\\s+-\\.7552913\\s+8\\.000731")
  expect_manual_output_match(res, "16-04-08\\s+4\\.432173\\s+1\\.589997\\s+2\\.79\\s+0\\.046\\s+\\.0541623\\s+8\\.810185")
  expect_manual_output_match(res, "10-10-10\\s+4\\.922803\\s+1\\.589997\\s+3\\.10\\s+0\\.019\\s+\\.5447922\\s+9\\.300815")

  # Subset i(2/5).fertilizer: 6 comparisons
  expect_manual_output_match(res, "fertilizer\\s+6")
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-3\\.87\\s+0\\.001\\s+-10\\.28133\\s+-2\\.040937")
  expect_manual_output_match(res, "10-08-22\\s+-4\\.861048\\s+1\\.589997\\s+-3\\.06\\s+0\\.013\\s+-8\\.981242\\s+-\\.7408538")
  expect_manual_output_match(res, "10-08-22\\s+-3\\.13209\\s+1\\.589997\\s+-1\\.97\\s+0\\.203\\s+-7\\.252284\\s+\\.9881042")
  expect_manual_output_match(res, "16-04-08\\s+-1\\.728958\\s+1\\.589997\\s+-1\\.09\\s+0\\.698\\s+-5\\.849152\\s+2\\.391236")
  expect_manual_output_match(res, "10-08-22\\s+1\\.300083\\s+1\\.589997\\s+0\\.82\\s+0\\.846\\s+-2\\.820111\\s+5\\.420278")
  # 1e-7 rounding on LL (.3119793 vs manual .3119792); verified exact via R qtukey(0.95, 4, 195)/sqrt(2).
  expect_manual_row_approx(
    res,
    "18-24-06 vs 16-04-08",
    c(4.432173, 1.589997, 2.79, 0.030, 0.3119792, 8.552368),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6),
    label = "tukey subset 4v3"
  )
})

test_that("pwcompare: Dunnett method default and b5 base (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield i.fertilizer",
      "pwcompare fertilizer, effects mcompare(dunnett)",
      'display "DN_MC=" r(mcmethod_vs)',
      "pwcompare b5.fertilizer, effects sort mcompare(dunnett)"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "DN_MC"), "dunnett")
  expect_manual_output_match(res, "fertilizer\\s+4")

  # Default base 10-10-10 (exact R dchisq integral gives c=2.461948026411 -> ~6.3e-5 CI diff vs Stata manual's implied c=2.4619877).
  expect_manual_row_approx(res, "10-08-22 vs 10-10-10", c(3.62272, 1.589997, 2.28, 0.079, -0.2918331, 7.537273), tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett 2v1")
  expect_manual_row_approx(res, "16-04-08 vs 10-10-10", c(0.4906299, 1.589997, 0.31, 0.994, -3.423923, 4.405183), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett 3v1")
  expect_manual_row_approx(res, "18-24-06 vs 10-10-10", c(4.922803, 1.589997, 3.10, 0.008, 1.00825, 8.837356), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett 4v1")
  expect_manual_row_approx(res, "29-03-04 vs 10-10-10", c(-1.238328, 1.589997, -0.78, 0.852, -5.152881, 2.676225), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett 5v1")

  # b5 base 29-03-04
  expect_manual_row_approx(res, "10-10-10 vs 29-03-04", c(1.238328, 1.589997, 0.78, 0.852, -2.676225, 5.152881), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett b5 1v5")
  expect_manual_row_approx(res, "16-04-08 vs 29-03-04", c(1.728958, 1.589997, 1.09, 0.649, -2.185595, 5.643511), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett b5 3v5")
  expect_manual_row_approx(res, "10-08-22 vs 29-03-04", c(4.861048, 1.589997, 3.06, 0.009, 0.9464951, 8.775601), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett b5 2v5")
  expect_manual_row_approx(res, "18-24-06 vs 29-03-04", c(6.161132, 1.589997, 3.87, 0.001, 2.246579, 10.07568), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-4, 1e-4), label = "dunnett b5 4v5")
})

test_that("pwcompare: two-way model interaction groups and marginal means (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield fertilizer##irrigation",
      "pwcompare fertilizer#irrigation, sort groups mcompare(tukey)",
      "pwcompare fertilizer, sort effects mcompare(tukey)"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "F\\(9,\\s*190\\)\\s*=\\s*27\\.63")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.5669")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.5464")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*4\\.9935")

  # Cell means groups with Tukey (45 comparisons)
  expect_manual_output_match(res, "fertilizer#irrigation\\s+45")
  expect_manual_output_match(res, "29-03-04#0\\s+35\\.69507\\s+1\\.116571\\s+A\\b")
  expect_manual_output_match(res, "16-04-08#0\\s+36\\.34383\\s+1\\.116571\\s+A\\b")
  expect_manual_output_match(res, "10-10-10#0\\s+36\\.91257\\s+1\\.116571\\s+AB\\b")
  expect_manual_output_match(res, "10-08-22#0\\s+38\\.79482\\s+1\\.116571\\s+AB\\b")
  expect_manual_output_match(res, "18-24-06#0\\s+41\\.81757\\s+1\\.116571\\s+BC\\b")
  expect_manual_output_match(res, "29-03-04#1\\s+44\\.55313\\s+1\\.116571\\s+CD\\b")
  expect_manual_output_match(res, "10-10-10#1\\s+45\\.81229\\s+1\\.116571\\s+CDE\\b")
  expect_manual_output_match(res, "16-04-08#1\\s+47\\.36229\\s+1\\.116571\\s+DEF\\b")
  expect_manual_output_match(res, "18-24-06#1\\s+50\\.7529\\s+1\\.116571\\s+EF\\b")
  expect_manual_output_match(res, "10-08-22#1\\s+51\\.17547\\s+1\\.116571\\s+F\\b")

  # Marginal means of fertilizer from two-way model (10 comparisons)
  expect_manual_output_match(res, "fertilizer\\s+10")
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.116571\\s+-5\\.52\\s+0\\.000\\s+-9\\.236338\\s+-3\\.085925")
  expect_manual_output_match(res, "10-08-22\\s+-4\\.861048\\s+1\\.116571\\s+-4\\.35\\s+0\\.000\\s+-7\\.936255\\s+-1\\.785841")
  expect_manual_output_match(res, "10-08-22\\s+-3\\.13209\\s+1\\.116571\\s+-2\\.81\\s+0\\.044\\s+-6\\.207297\\s+-\\.0568832")
  expect_manual_output_match(res, "16-04-08\\s+-1\\.728958\\s+1\\.116571\\s+-1\\.55\\s+0\\.532\\s+-4\\.804165\\s+1\\.346249")
  expect_manual_output_match(res, "10-10-10\\s+-1\\.238328\\s+1\\.116571\\s+-1\\.11\\s+0\\.802\\s+-4\\.313535\\s+1\\.836879")
  expect_manual_output_match(res, "10-10-10\\s+\\.4906299\\s+1\\.116571\\s+0\\.44\\s+0\\.992\\s+-2\\.584577\\s+3\\.565837")
  expect_manual_output_match(res, "10-08-22\\s+1\\.300083\\s+1\\.116571\\s+1\\.16\\s+0\\.772\\s+-1\\.775123\\s+4\\.37529")
  expect_manual_output_match(res, "10-10-10\\s+3\\.62272\\s+1\\.116571\\s+3\\.24\\s+0\\.012\\s+\\.5475131\\s+6\\.697927")
  expect_manual_output_match(res, "16-04-08\\s+4\\.432173\\s+1\\.116571\\s+3\\.97\\s+0\\.001\\s+1\\.356967\\s+7\\.50738")
  expect_manual_output_match(res, "10-10-10\\s+4\\.922803\\s+1\\.116571\\s+4\\.41\\s+0\\.000\\s+1\\.847597\\s+7\\.99801")
})

test_that("pwcompare: two-way pwmean cross-check (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "pwmean yield, over(fertilizer irrigation) sort group mcompare(tukey)"
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "29-03-04#0\\s+35\\.69507\\s+1\\.116571\\s+A\\b")
  expect_manual_output_match(res, "10-08-22#1\\s+51\\.17547\\s+1\\.116571\\s+F\\b")
})

test_that("pwcompare: pairwise comparisons of slopes with Scheffe (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield fertilizer##c.N03_N",
      "pwcompare fertilizer#c.N03_N, pveffects sort mcompare(scheffe)",
      'display "SC_MC=" r(mcmethod_vs)'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "SC_MC"), "scheffe")
  expect_manual_output_match(res, "F\\(9,\\s*190\\)\\s*=\\s*37\\.61")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6405")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*4\\.5495")

  expect_manual_output_match(res, "fertilizer#c\\.N03_N\\s+10")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 10-10-10\\s+", c(-3.275947, 0.8247385, -3.97, 0.004), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 1")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 10-10-10\\s+", c(-2.97627, 0.9136338, -3.26, 0.034), tol = c(1e-5, 1e-6, 1e-2, 1e-3), label = "slope 2")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 16-04-08\\s+", c(-2.270237, 0.4691771, -4.84, 0.000), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 3")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 10-08-22\\s+", c(-1.993909, 0.4550851, -4.38, 0.001), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 4")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 16-04-08\\s+", c(-1.97056, 0.612095, -3.22, 0.038), tol = c(1e-5, 1e-6, 1e-2, 1e-3), label = "slope 5")
  expect_manual_row_approx(res, "^\\s*18-24-06 vs 10-08-22\\s+", c(-1.694232, 0.6013615, -2.82, 0.099), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 6")
  expect_manual_row_approx(res, "^\\s*10-08-22 vs 10-10-10\\s+", c(-1.282039, 0.8953419, -1.43, 0.727), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 7")
  expect_manual_row_approx(res, "^\\s*16-04-08 vs 10-10-10\\s+", c(-1.00571, 0.9025862, -1.11, 0.871), tol = c(1e-5, 1e-6, 1e-2, 1e-3), label = "slope 8")
  expect_manual_row_approx(res, "^\\s*29-03-04 vs 18-24-06\\s+", c(-0.2996772, 0.4900939, -0.61, 0.984), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 9")
  expect_manual_row_approx(res, "^\\s*16-04-08 vs 10-08-22\\s+", c(0.276328, 0.5844405, 0.47, 0.994), tol = c(1e-6, 1e-6, 1e-2, 1e-3), label = "slope 10")
})

test_that("pwcompare: nonlinear model logit with bonferroni and or (hospital.dta)", {
  res <- run_manual_example(
    c(
      'use "hospital.dta", clear',
      "logit satisfied i.hospital",
      "pwcompare hospital, cimargins",
      "pwcompare hospital, effects mcompare(bonferroni)",
      "pwcompare hospital, effects mcompare(bonferroni) or"
    ),
    data = c("hospital")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s*=\\s*802")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*12\\.49")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0019")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-387\\.47679")

  # cimargins
  expect_manual_row_approx(res, "^\\s*1\\s+", c(1.034708, 0.1391469, 0.7619855, 1.307431), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "hosp 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(1.569521, 0.1620618, 1.251886, 1.887157), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "hosp 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(1.77016, 0.1732277, 1.43064, 2.10968), tol = c(1e-5, 1e-6, 1e-5, 1e-5), label = "hosp 3")

  # Bonferroni log odds
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(0.5348129, 0.2136021, 2.50, 0.037, 0.0234537, 1.046172), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "logodds 2v1")
  expect_manual_row_approx(res, "^\\s*3 vs 1\\s+", c(0.7354519, 0.2221929, 3.31, 0.003, 0.2035265, 1.267377), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "logodds 3v1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(0.200639, 0.2372169, 0.85, 1.000, -0.3672535, 0.7685314), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "logodds 3v2")

  # Bonferroni odds ratios (1e-7 last-digit diffs verified against R glm())
  expect_manual_output_match(res, "Odds ratio\\s+Std\\. err\\.\\s+z\\s+P>\\|z\\|")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(1.707129, 0.3646464, 2.50, 0.037, 1.023731, 2.846733), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "or 2v1")
  expect_manual_row_approx(res, "^\\s*3 vs 1\\s+", c(2.086425, 0.4635888, 3.31, 0.003, 1.225718, 3.551525), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 2e-6), label = "or 3v1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(1.222183, 0.2899226, 0.85, 1.000, 0.6926341, 2.156597), tol = c(2e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "or 3v2")
})

test_that("pwcompare: multiple-equation model mvreg (jaw.dta)", {
  res <- run_manual_example(
    c(
      'use "jaw.dta", clear',
      "mvreg y1 y2 y3 = i.fracture",
      "pwcompare fracture, mcompare(bonferroni)",
      "pwcompare fracture, equation(y2) mcompare(bonferroni)",
      "pwcompare _eqns, mcompare(bonferroni)"
    ),
    data = c("jaw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # mvreg summary
  expect_manual_output_match(res, "y1\\s+27\\s+3\\s+10\\.42366\\s+0\\.2966\\s+5\\.060804\\s+0\\.0147")
  expect_manual_output_match(res, "y2\\s+27\\s+3\\s+6\\.325398\\s+0\\.1341\\s+1\\.858342\\s+0\\.1777")
  expect_manual_output_match(res, "y3\\s+27\\s+3\\s+5\\.976973\\s+0\\.1024\\s+1\\.368879\\s+0\\.2735")

  # y1 comparisons
  expect_manual_output_match(res, "One compound fracture\\s+-8\\.833333\\s+4\\.957441\\s+-21\\.59201\\s+3\\.925341")
  expect_manual_output_match(res, "One compound fracture\\s+6\\s+5\\.394759\\s+-7\\.884173\\s+19\\.88417")
  expect_manual_output_match(res, "Two compound fractures\\s+14\\.83333\\s+4\\.75773\\s+2\\.588644\\s+27\\.07802")

  # y2 comparisons
  expect_manual_output_match(res, "One compound fracture\\s+-5\\.761905\\s+3\\.008327\\s+-13\\.50426\\s+1\\.980449")
  expect_manual_output_match(res, "One compound fracture\\s+-3\\.053571\\s+3\\.273705\\s+-11\\.47891\\s+5\\.371769")
  expect_manual_output_match(res, "Two compound fractures\\s+2\\.708333\\s+2\\.887136\\s+-4\\.722119\\s+10\\.13879")

  # _eqns comparisons
  expect_manual_output_match(res, "_eqns\\s+3")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(-0.5654762, 2.545923, -7.117768, 5.986815), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "eqns 2v1")
  expect_manual_row_approx(res, "^\\s*3 vs 1\\s+", c(24.24603, 2.320677, 18.27344, 30.21862), tol = c(1e-5, 1e-6, 1e-5, 1e-5), label = "eqns 3v1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(24.81151, 2.368188, 18.71664, 30.90637), tol = c(1e-5, 1e-6, 1e-5, 1e-5), label = "eqns 3v2")
})

test_that("pwcompare: unbalanced data asobserved sidak (cholesterol3.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol3.dta", clear',
      "anova chol race##agegrp",
      "pwcompare race, asobserved mcompare(sidak)",
      'display "UB_BAL=" r(balanced)',
      'display "UB_MM=" r(margin_method)',
      'display "UB_MC=" r(mcmethod_vs)'
    ),
    data = c("cholesterol3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "UB_BAL"), 0)
  expect_identical(manual_tag(res, "UB_MM"), "asobserved")
  expect_identical(manual_tag(res, "UB_MC"), "sidak")
  expect_manual_output_match(res, "race\\s+230\\.7544\\s+2\\s+115\\.3772\\s+1\\.64\\s+0\\.2029")
  expect_manual_output_match(res, "agegrp\\s+13857\\.988\\s+4\\s+3464\\.4969\\s+49\\.39\\s+0\\.0000")
  expect_manual_output_match(res, "race#agegrp\\s+857\\.81521\\s+8\\s+107\\.2269\\s+1\\.53\\s+0\\.1701")
  expect_manual_output_match(res, "Margins:\\s+asobserved")
  expect_manual_row_approx(res, "^\\s*White vs Black\\s+", c(-7.232433, 2.686089, -13.85924, -0.6056277), tol = c(1e-6, 1e-6, 1e-5, 1e-6), label = "sidak WvB")
  expect_manual_row_approx(res, "^\\s*Other vs Black\\s+", c(-5.231198, 2.651203, -11.77194, 1.309541), tol = c(1e-6, 1e-6, 1e-5, 1e-6), label = "sidak OvB")
  expect_manual_row_approx(res, "^\\s*Other vs White\\s+", c(2.001235, 2.414964, -3.956682, 7.959152), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "sidak OvW")
})

test_that("pwcompare: empty cells emptycells(reweight) (cholesterol2.dta)", {
  res <- run_manual_example(
    c(
      'use "cholesterol2.dta", clear',
      "tabulate race agegrp",
      "anova chol race##agegrp",
      "pwcompare race, emptycells(reweight)",
      'display "EC_OPT=" r(emptycells)'
    ),
    data = c("cholesterol2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "EC_OPT"), "reweight")
  expect_manual_output_match(res, "White\\s+5\\s+0\\s+5\\s+5\\s+5\\s+20")
  expect_manual_output_match(res, "race\\s+305\\.49046\\s+2\\s+152\\.74523\\s+1\\.70\\s+0\\.1914")
  expect_manual_output_match(res, "agegrp\\s+14387\\.856\\s+4\\s+3596\\.964\\s+40\\.10\\s+0\\.0000")
  expect_manual_output_match(res, "race#agegrp\\s+795\\.80757\\s+7\\s+113\\.6868\\s+1\\.27\\s+0\\.2831")
  expect_manual_output_match(res, "Empty cells:\\s+reweight")
  expect_manual_row_approx(res, "^\\s*White vs Black\\s+", c(2.922769, 2.841166, -2.768769, 8.614308), tol = c(1e-6, 1e-6, 1e-6, 1e-6), label = "ec WvB")
  expect_manual_row_approx(res, "^\\s*Other vs Black\\s+", c(-4.12621, 2.678677, -9.492244, 1.239824), tol = c(1e-5, 1e-6, 1e-6, 1e-6), label = "ec OvB")
  expect_manual_row_approx(res, "^\\s*Other vs White\\s+", c(-7.048979, 2.841166, -12.74052, -1.35744), tol = c(1e-6, 1e-6, 1e-5, 1e-5), label = "ec OvW")
})

test_that("pwcompare: post option stores e() results (yield.dta)", {
  res <- run_manual_example(
    c(
      'use "yield.dta", clear',
      "regress yield i.fertilizer",
      "pwcompare fertilizer, post",
      'display "E_CMD=" e(cmd)',
      'display "E_EST=" e(est_cmd)',
      'display "E_PROP=" e(properties)',
      'display "E_DFR=" e(df_r)',
      'display "E_KT=" e(k_terms)',
      'display "E_BAL=" e(balanced)',
      'display "E_MM=" e(margin_method)',
      'display "E_BC=" colsof(e(b))',
      'display "E_VR=" rowsof(e(V))',
      'display "E_BVSC=" colsof(e(b_vs))',
      'display "E_VVSR=" rowsof(e(V_vs))',
      'display "E_MR=" rowsof(e(M))',
      'display "E_LR=" rowsof(e(L))'
    ),
    data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "pwcompare")
  expect_identical(manual_tag(res, "E_EST"), "regress")
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_equal(manual_num(res, "E_DFR"), 195)
  expect_equal(manual_num(res, "E_KT"), 1)
  expect_equal(manual_num(res, "E_BAL"), 1)
  expect_identical(manual_tag(res, "E_MM"), "asbalanced")
  expect_equal(manual_num(res, "E_BC"), 5)
  expect_equal(manual_num(res, "E_VR"), 5)
  expect_equal(manual_num(res, "E_BVSC"), 10)
  expect_equal(manual_num(res, "E_VVSR"), 10)
  expect_equal(manual_num(res, "E_MR"), 5)
  expect_equal(manual_num(res, "E_LR"), 10)
})
