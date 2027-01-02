# Stata 19 Survival Analysis Reference Manual — sts
# https://www.stata.com/manuals/ststs.pdf
#
# Worked examples:
# - Example 1: Quick survey of sts commands on drugtr.dta
#   (Note: pdftotext dropped underscores in lines 79 and 81 of ststs.txt;
#    original variable names are surv_by_drug and haz_by_drug.)
# - Listing, graphing, generating, comparing, and testing on stan3.dta
# - Covariate-adjusted estimates on drug2.dta (by + adjustfor, at(age=50),
#   centered age50, default age=0, strata + adjustfor)
# - Counting the number lost to censoring on drug2.dta and stan3.dta

test_that("ST manual 034 sts: Example 1 drugtr.dta quick survey", {
  res <- run_manual_example(
    c(
      'use "drugtr.dta", clear',
      'display "G1_BEGIN"',
      'sts graph',
      'graph export "ex1_s.svg", replace',
      'sts graph, by(drug)',
      'graph export "ex1_s_drug.svg", replace',
      'sts graph, cumhaz',
      'graph export "ex1_ch.svg", replace',
      'sts graph, cumhaz by(drug)',
      'graph export "ex1_ch_drug.svg", replace',
      'sts graph, hazard',
      'graph export "ex1_h.svg", replace',
      'sts graph, hazard by(drug)',
      'graph export "ex1_h_drug.svg", replace',
      'display "L1_BEGIN"',
      'sts list',
      'display "L2_BEGIN"',
      'sts list, by(drug) compare',
      'display "L3_BEGIN"',
      'sts list, cumhaz',
      'display "L4_BEGIN"',
      'sts list, cumhaz by(drug) compare',
      'display "GEN_BEGIN"',
      'sts gen surv = s',
      'sts gen surv_by_drug = s, by(drug)',
      'sts gen haz = na',
      'sts gen haz_by_drug = na, by(drug)',
      'display "T1_BEGIN"',
      'sts test drug',
      'display "T2_BEGIN"',
      'gen agecat = autocode(age,4,47,67)',
      'sts test drug, strata(agecat)'
    ),
    data = "drugtr"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(manual_section(res, "L1_BEGIN", "L2_BEGIN"), "Kaplan-\\s*Meier survivor function")
  expect_manual_output_match(manual_section(res, "L2_BEGIN", "L3_BEGIN"), "By variable:\\s*drug")
  expect_manual_output_match(manual_section(res, "L3_BEGIN", "L4_BEGIN"), "Nelson-\\s*Aalen cumulative hazard function")
  expect_manual_output_match(manual_section(res, "L4_BEGIN", "GEN_BEGIN"), "Nelson-\\s*Aalen cumulative hazard function")
  expect_manual_output_match(manual_section(res, "T1_BEGIN", "T2_BEGIN"), "Log-rank test")
  expect_manual_output_match(manual_section(res, "T2_BEGIN"), "Stratified log-rank test")

  plots <- c("ex1_s.svg", "ex1_s_drug.svg", "ex1_ch.svg", "ex1_ch_drug.svg", "ex1_h.svg", "ex1_h_drug.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("ST manual 034 sts: stan3.dta list, graph, generate, compare, test", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset, noshow',
      'display "LIST1_BEGIN"',
      'sts list',
      'display "G1_BEGIN"',
      'sts graph',
      'graph export "stan3_s.svg", replace',
      'display "GEN_BEGIN"',
      'sts gen survf = s',
      'sort t1',
      'list t1 survf in 1/10',
      'display "G2_BEGIN"',
      'sts graph, by(posttran)',
      'graph export "stan3_s_posttran.svg", replace',
      'sts graph, cumhaz by(posttran)',
      'graph export "stan3_ch_posttran.svg", replace',
      'display "LIST2_BEGIN"',
      'sts list, by(posttran) enter',
      'display "CMP1_BEGIN"',
      'sts list, by(posttran) compare',
      'display "CMP2_BEGIN"',
      'sts list, cumhaz by(posttran) compare',
      'display "T1_BEGIN"',
      'sts test posttran',
      'display "T2_BEGIN"',
      'sts test posttran, wilcoxon',
      'display "LIST3_BEGIN"',
      'sts list, by(posttran)',
      'display "LIST4_BEGIN"',
      'sts list, enter'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  l1 <- manual_section(res, "LIST1_BEGIN", "G1_BEGIN")
  expect_manual_output_match(l1, "Kaplan-\\s*Meier survivor function")
  expect_manual_row_approx(l1, "^\\s*1\\s+", c(103, 1, 0, 0.9903, 0.0097, 0.9331, 0.9986), tol = 5e-4, label = "l1 t=1")
  expect_manual_row_approx(l1, "^\\s*2\\s+", c(102, 3, 0, 0.9612, 0.0190, 0.8998, 0.9852), tol = 5e-4, label = "l1 t=2")
  expect_manual_row_approx(l1, "^\\s*3\\s+", c(99, 3, 0, 0.9320, 0.0248, 0.8627, 0.9670), tol = 5e-4, label = "l1 t=3")
  expect_manual_row_approx(l1, "^\\s*5\\s+", c(96, 1, 0, 0.9223, 0.0264, 0.8507, 0.9604), tol = 5e-4, label = "l1 t=5")
  expect_manual_row_approx(l1, "^\\s*1571\\s+", c(3, 0, 1, 0.1519, 0.0493, 0.0713, 0.2606), tol = 5e-4, label = "l1 t=1571")
  expect_manual_row_approx(l1, "^\\s*1586\\s+", c(2, 0, 1, 0.1519, 0.0493, 0.0713, 0.2606), tol = 5e-4, label = "l1 t=1586")
  expect_manual_row_approx(l1, "^\\s*1799\\s+", c(1, 0, 1, 0.1519, 0.0493, 0.0713, 0.2606), tol = 5e-4, label = "l1 t=1799")
  expect_manual_output_match(l1, "Note:\\s*Net lost equals the number lost minus the number who entered\\.")

  gn <- manual_section(res, "GEN_BEGIN", "G2_BEGIN")
  expect_manual_row_approx(gn, "^\\s*1\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "gen 1")
  expect_manual_row_approx(gn, "^\\s*4\\.\\s+", c(1, 0.99029126), tol = 1e-6, label = "gen 4")
  expect_manual_row_approx(gn, "^\\s*5\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "gen 5")
  expect_manual_row_approx(gn, "^\\s*10\\.\\s+", c(2, 0.96116505), tol = 1e-6, label = "gen 10")

  l2 <- manual_section(res, "LIST2_BEGIN", "CMP1_BEGIN")
  expect_manual_output_match(l2, "posttran=0")
  expect_manual_output_match(l2, "posttran=1")
  expect_manual_row_approx(l2, "^\\s*0\\s+", c(0, 0, 0, 103, 1.0000), tol = 5e-4, label = "l2 p0 t=0")
  expect_manual_row_approx(l2, "^\\s*1\\s+", c(103, 1, 3, 0, 0.9903, 0.0097, 0.9331, 0.9986), tol = 5e-4, occurrence = 1L, label = "l2 p0 t=1")
  expect_manual_row_approx(l2, "^\\s*2\\s+", c(99, 3, 3, 0, 0.9603, 0.0195, 0.8976, 0.9849), tol = 5e-4, occurrence = 1L, label = "l2 p0 t=2")
  expect_manual_row_approx(l2, "^\\s*3\\s+", c(93, 3, 3, 0, 0.9293, 0.0258, 0.8574, 0.9657), tol = 5e-4, occurrence = 1L, label = "l2 p0 t=3")
  expect_manual_row_approx(l2, "^\\s*427\\s+", c(2, 0, 1, 0, 0.2359, 0.1217, 0.0545, 0.4882), tol = 5e-4, label = "l2 p0 t=427")
  expect_manual_row_approx(l2, "^\\s*1400\\s+", c(1, 0, 1, 0, 0.2359, 0.1217, 0.0545, 0.4882), tol = 5e-4, label = "l2 p0 t=1400")
  expect_manual_row_approx(l2, "^\\s*1\\s+", c(0, 0, 0, 3, 1.0000), tol = 5e-4, occurrence = 2L, label = "l2 p1 t=1")
  expect_manual_row_approx(l2, "^\\s*5\\.1\\s+", c(14, 1, 0, 0, 0.9286, 0.0688, 0.5908, 0.9896), tol = 5e-4, label = "l2 p1 t=5.1")
  expect_manual_row_approx(l2, "^\\s*1586\\s+", c(2, 0, 1, 0, 0.1420, 0.0546, 0.0566, 0.2653), tol = 5e-4, label = "l2 p1 t=1586")
  expect_manual_row_approx(l2, "^\\s*1799\\s+", c(1, 0, 1, 0, 0.1420, 0.0546, 0.0566, 0.2653), tol = 5e-4, label = "l2 p1 t=1799")

  c1 <- manual_section(res, "CMP1_BEGIN", "CMP2_BEGIN")
  expect_manual_row_approx(c1, "Time\\s+1\\s+", c(0.9903, 1.0000), tol = 5e-4, label = "c1 t=1")
  expect_manual_row_approx(c1, "^\\s*225\\s+", c(0.4422, 0.3934), tol = 5e-4, label = "c1 t=225")
  expect_manual_row_approx(c1, "^\\s*449\\s+", c(0.2359, 0.3304), tol = 5e-4, label = "c1 t=449")
  expect_manual_row_approx(c1, "^\\s*673\\s+", c(0.2359, 0.3139), tol = 5e-4, label = "c1 t=673")
  expect_manual_row_approx(c1, "^\\s*897\\s+", c(0.2359, 0.2535), tol = 5e-4, label = "c1 t=897")
  expect_manual_row_approx(c1, "^\\s*1121\\s+", c(0.2359, 0.1774), tol = 5e-4, label = "c1 t=1121")
  expect_manual_row_approx(c1, "^\\s*1345\\s+", c(0.2359, 0.1774), tol = 5e-4, label = "c1 t=1345")
  expect_manual_row_approx(c1, "^\\s*1569\\s+\\.\\s+", 0.1420, tol = 5e-4, label = "c1 t=1569")
  expect_manual_row_approx(c1, "^\\s*1793\\s+\\.\\s+", 0.1420, tol = 5e-4, label = "c1 t=1793")
  expect_manual_output_match(c1, "^\\s*2017\\s+\\.\\s+\\.")

  c2 <- manual_section(res, "CMP2_BEGIN", "T1_BEGIN")
  expect_manual_row_approx(c2, "Time\\s+1\\s+", c(0.0097, 0.0000), tol = 5e-4, label = "c2 t=1")
  expect_manual_row_approx(c2, "^\\s*225\\s+", c(0.7896, 0.9145), tol = 5e-4, label = "c2 t=225")
  expect_manual_row_approx(c2, "^\\s*449\\s+", c(1.3229, 1.0850), tol = 5e-4, label = "c2 t=449")
  expect_manual_row_approx(c2, "^\\s*673\\s+", c(1.3229, 1.1350), tol = 5e-4, label = "c2 t=673")
  expect_manual_row_approx(c2, "^\\s*897\\s+", c(1.3229, 1.3411), tol = 5e-4, label = "c2 t=897")
  expect_manual_row_approx(c2, "^\\s*1121\\s+", c(1.3229, 1.6772), tol = 5e-4, label = "c2 t=1121")
  expect_manual_row_approx(c2, "^\\s*1345\\s+", c(1.3229, 1.6772), tol = 5e-4, label = "c2 t=1345")
  expect_manual_row_approx(c2, "^\\s*1569\\s+\\.\\s+", 1.8772, tol = 5e-4, label = "c2 t=1569")
  expect_manual_row_approx(c2, "^\\s*1793\\s+\\.\\s+", 1.8772, tol = 5e-4, label = "c2 t=1793")
  expect_manual_output_match(c2, "^\\s*2017\\s+\\.\\s+\\.")

  t1 <- manual_section(res, "T1_BEGIN", "T2_BEGIN")
  expect_manual_row_approx(t1, "^\\s*0\\s+", c(30, 31.20), tol = 2e-2, label = "t1 g0")
  expect_manual_row_approx(t1, "^\\s*1\\s+", c(45, 43.80), tol = 2e-2, label = "t1 g1")
  expect_manual_row_approx(t1, "^\\s*Total\\s+", c(75, 75.00), tol = 2e-2, label = "t1 total")
  expect_manual_row_approx(t1, "chi2\\(1\\)\\s*=", 0.13, tol = 2e-2, label = "t1 chi2")
  expect_manual_row_approx(t1, "Pr>chi2\\s*=", 0.7225, tol = 2e-3, label = "t1 p")

  t2 <- manual_section(res, "T2_BEGIN", "LIST3_BEGIN")
  expect_manual_row_approx(t2, "^\\s*0\\s+", c(30, 31.20, -85), tol = 2e-2, label = "t2 g0")
  expect_manual_row_approx(t2, "^\\s*1\\s+", c(45, 43.80, 85), tol = 2e-2, label = "t2 g1")
  expect_manual_row_approx(t2, "^\\s*Total\\s+", c(75, 75.00, 0), tol = 2e-2, label = "t2 total")
  expect_manual_row_approx(t2, "chi2\\(1\\)\\s*=", 0.14, tol = 2e-2, label = "t2 chi2")
  expect_manual_row_approx(t2, "Pr>chi2\\s*=", 0.7083, tol = 2e-3, label = "t2 p")

  l3 <- manual_section(res, "LIST3_BEGIN", "LIST4_BEGIN")
  expect_manual_row_approx(l3, "^\\s*1\\s+", c(0, 0, -3, 1.0000), tol = 5e-4, occurrence = 2L, label = "l3 p1 t=1")
  expect_manual_row_approx(l3, "^\\s*2\\s+", c(3, 0, -3, 1.0000), tol = 5e-4, occurrence = 2L, label = "l3 p1 t=2")
  expect_manual_row_approx(l3, "^\\s*4\\s+", c(9, 0, -2, 1.0000), tol = 5e-4, label = "l3 p1 t=4")
  expect_manual_row_approx(l3, "^\\s*6\\s+", c(13, 0, -1, 0.9286, 0.0688, 0.5908, 0.9896), tol = 5e-4, label = "l3 p1 t=6")

  l4 <- manual_section(res, "LIST4_BEGIN")
  expect_manual_row_approx(l4, "^\\s*0\\s+", c(0, 0, 0, 103, 1.0000), tol = 5e-4, label = "l4 t=0")
  expect_manual_row_approx(l4, "^\\s*1\\s+", c(103, 1, 3, 3, 0.9903, 0.0097, 0.9331, 0.9986), tol = 5e-4, label = "l4 t=1")
  expect_manual_row_approx(l4, "^\\s*2\\s+", c(102, 3, 3, 3, 0.9612, 0.0190, 0.8998, 0.9852), tol = 5e-4, label = "l4 t=2")
  expect_manual_row_approx(l4, "^\\s*3\\s+", c(99, 3, 3, 3, 0.9320, 0.0248, 0.8627, 0.9670), tol = 5e-4, label = "l4 t=3")

  plots <- c("stan3_s.svg", "stan3_s_posttran.svg", "stan3_ch_posttran.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)
})

test_that("ST manual 034 sts: drug2.dta covariate-adjusted estimates and counting lost", {
  res <- run_manual_example(
    c(
      'use "drug2.dta", clear',
      'display "ST_BEGIN"',
      'st',
      'display "DESC_BEGIN"',
      'stdescribe',
      'display "SUM_BEGIN"',
      'summarize age drug',
      'display "G1_BEGIN"',
      'sts graph, by(drug)',
      'graph export "drug2_s_drug.svg", replace',
      'sts graph, by(drug) adjustfor(age, at(age=50))',
      'graph export "drug2_adj50.svg", replace',
      'generate age50 = age-50',
      'sts graph, by(drug) adjustfor(age50)',
      'graph export "drug2_age50.svg", replace',
      'display "ADJ50_BEGIN"',
      'sts list, by(drug) adjustfor(age, at(age=50)) compare',
      'display "ADJ0_BEGIN"',
      'sts list, by(drug) adjustfor(age) compare',
      'display "STRATA_BEGIN"',
      'sts list, strata(drug) adjustfor(age, at(age=50)) compare',
      'display "FULL_BEGIN"',
      'sts list',
      'display "GLOST_BEGIN"',
      'sts graph, lost',
      'graph export "drug2_lost.svg", replace'
    ),
    data = "drug2"
  )

  expect_identical(res$status, 0L, info = res$output)

  desc <- manual_section(res, "DESC_BEGIN", "SUM_BEGIN")
  expect_manual_row_approx(desc, "Number of subjects\\s+", 48, tol = 0, label = "stdesc subj")
  expect_manual_row_approx(desc, "Time at risk\\s+", c(744, 15.5, 1, 12.5, 39), tol = 1e-3, label = "stdesc tar")
  expect_manual_row_approx(desc, "Failures\\s+", c(31, 0.6458333, 0, 1, 1), tol = 1e-5, label = "stdesc fail")

  sm <- manual_section(res, "SUM_BEGIN", "G1_BEGIN")
  expect_manual_row_approx(sm, "^\\s*age\\s+", c(48, 47.125, 9.492718, 32, 67), tol = 1e-4, label = "sum age")
  expect_manual_row_approx(sm, "^\\s*drug\\s+", c(48, 0.5833333, 0.4982238, 0, 1), tol = 1e-4, label = "sum drug")

  adj50 <- manual_section(res, "ADJ50_BEGIN", "ADJ0_BEGIN")
  expect_manual_row_approx(adj50, "Time\\s+1\\s+", c(0.9463, 1.0000), tol = 5e-4, label = "adj50 t=1")
  expect_manual_row_approx(adj50, "^\\s*5\\s+", c(0.7439, 1.0000), tol = 5e-4, label = "adj50 t=5")
  expect_manual_row_approx(adj50, "^\\s*9\\s+", c(0.6135, 0.7358), tol = 5e-4, label = "adj50 t=9")
  expect_manual_row_approx(adj50, "^\\s*13\\s+", c(0.3770, 0.5588), tol = 5e-4, label = "adj50 t=13")
  expect_manual_row_approx(adj50, "^\\s*17\\s+", c(0.2282, 0.4668), tol = 5e-4, label = "adj50 t=17")
  expect_manual_row_approx(adj50, "^\\s*21\\s+", c(0.2282, 0.4668), tol = 5e-4, label = "adj50 t=21")
  expect_manual_row_approx(adj50, "^\\s*25\\s+\\.\\s+", 0.1342, tol = 5e-4, label = "adj50 t=25")
  expect_manual_row_approx(adj50, "^\\s*29\\s+\\.\\s+", 0.0872, tol = 5e-4, label = "adj50 t=29")
  expect_manual_row_approx(adj50, "^\\s*33\\s+\\.\\s+", 0.0388, tol = 5e-4, label = "adj50 t=33")
  expect_manual_row_approx(adj50, "^\\s*37\\s+\\.\\s+", 0.0388, tol = 5e-4, label = "adj50 t=37")
  expect_manual_output_match(adj50, "^\\s*41\\s+\\.\\s+\\.")

  adj0 <- manual_section(res, "ADJ0_BEGIN", "STRATA_BEGIN")
  expect_manual_row_approx(adj0, "Time\\s+1\\s+", c(0.9994, 1.0000), tol = 5e-4, label = "adj0 t=1")
  expect_manual_row_approx(adj0, "^\\s*5\\s+", c(0.9970, 1.0000), tol = 5e-4, label = "adj0 t=5")
  expect_manual_row_approx(adj0, "^\\s*9\\s+", c(0.9951, 0.9995), tol = 5e-4, label = "adj0 t=9")
  expect_manual_row_approx(adj0, "^\\s*13\\s+", c(0.9903, 0.9990), tol = 5e-4, label = "adj0 t=13")
  expect_manual_row_approx(adj0, "^\\s*17\\s+", c(0.9853, 0.9987), tol = 5e-4, label = "adj0 t=17")
  expect_manual_row_approx(adj0, "^\\s*21\\s+", c(0.9853, 0.9987), tol = 5e-4, label = "adj0 t=21")
  expect_manual_row_approx(adj0, "^\\s*25\\s+\\.\\s+", 0.9965, tol = 5e-4, label = "adj0 t=25")
  expect_manual_row_approx(adj0, "^\\s*29\\s+\\.\\s+", 0.9958, tol = 5e-4, label = "adj0 t=29")
  expect_manual_row_approx(adj0, "^\\s*33\\s+\\.\\s+", 0.9944, tol = 5e-4, label = "adj0 t=33")
  expect_manual_row_approx(adj0, "^\\s*37\\s+\\.\\s+", 0.9944, tol = 5e-4, label = "adj0 t=37")

  strata <- manual_section(res, "STRATA_BEGIN", "FULL_BEGIN")
  expect_manual_output_match(strata, "Stratified covariate-adjusted survivor function")
  expect_manual_row_approx(strata, "Time\\s+1\\s+", c(0.9526, 1.0000), tol = 5e-4, label = "strata t=1")
  expect_manual_row_approx(strata, "^\\s*5\\s+", c(0.7668, 1.0000), tol = 5e-4, label = "strata t=5")
  expect_manual_row_approx(strata, "^\\s*9\\s+", c(0.6417, 0.7626), tol = 5e-4, label = "strata t=9")
  expect_manual_row_approx(strata, "^\\s*13\\s+", c(0.4080, 0.5995), tol = 5e-4, label = "strata t=13")
  expect_manual_row_approx(strata, "^\\s*17\\s+", c(0.2541, 0.5139), tol = 5e-4, label = "strata t=17")
  expect_manual_row_approx(strata, "^\\s*21\\s+", c(0.2541, 0.5139), tol = 5e-4, label = "strata t=21")
  expect_manual_row_approx(strata, "^\\s*25\\s+\\.\\s+", 0.1800, tol = 5e-4, label = "strata t=25")
  expect_manual_row_approx(strata, "^\\s*29\\s+\\.\\s+", 0.1247, tol = 5e-4, label = "strata t=29")
  expect_manual_row_approx(strata, "^\\s*33\\s+\\.\\s+", 0.0614, tol = 5e-4, label = "strata t=33")
  expect_manual_row_approx(strata, "^\\s*37\\s+\\.\\s+", 0.0614, tol = 5e-4, label = "strata t=37")

  full <- manual_section(res, "FULL_BEGIN", "GLOST_BEGIN")
  expect_manual_row_approx(full, "^\\s*1\\s+", c(48, 2, 0, 0.9583, 0.0288, 0.8435, 0.9894), tol = 5e-4, label = "full t=1")
  expect_manual_row_approx(full, "^\\s*2\\s+", c(46, 1, 0, 0.9375, 0.0349, 0.8186, 0.9794), tol = 5e-4, label = "full t=2")
  expect_manual_row_approx(full, "^\\s*3\\s+", c(45, 1, 0, 0.9167, 0.0399, 0.7930, 0.9679), tol = 5e-4, label = "full t=3")
  expect_manual_row_approx(full, "^\\s*4\\s+", c(44, 2, 0, 0.8750, 0.0477, 0.7427, 0.9418), tol = 5e-4, label = "full t=4")
  expect_manual_row_approx(full, "^\\s*5\\s+", c(42, 2, 0, 0.8333, 0.0538, 0.6943, 0.9129), tol = 5e-4, label = "full t=5")
  expect_manual_row_approx(full, "^\\s*6\\s+", c(40, 2, 1, 0.7917, 0.0586, 0.6474, 0.8820), tol = 5e-4, label = "full t=6")
  expect_manual_row_approx(full, "^\\s*7\\s+", c(37, 1, 0, 0.7703, 0.0608, 0.6236, 0.8656), tol = 5e-4, label = "full t=7")
  expect_manual_row_approx(full, "^\\s*8\\s+", c(36, 3, 1, 0.7061, 0.0661, 0.5546, 0.8143), tol = 5e-4, label = "full t=8")
  expect_manual_row_approx(full, "^\\s*9\\s+", c(32, 0, 1, 0.7061, 0.0661, 0.5546, 0.8143), tol = 5e-4, label = "full t=9")
  expect_manual_row_approx(full, "^\\s*10\\s+", c(31, 1, 1, 0.6833, 0.0678, 0.5302, 0.7957), tol = 5e-4, label = "full t=10")
  expect_manual_row_approx(full, "^\\s*11\\s+", c(29, 2, 1, 0.6362, 0.0708, 0.4807, 0.7564), tol = 5e-4, label = "full t=11")
  expect_manual_row_approx(full, "^\\s*12\\s+", c(26, 2, 0, 0.5872, 0.0733, 0.4304, 0.7145), tol = 5e-4, label = "full t=12")
  expect_manual_row_approx(full, "^\\s*13\\s+", c(24, 1, 0, 0.5628, 0.0742, 0.4060, 0.6931), tol = 5e-4, label = "full t=13")
  expect_manual_row_approx(full, "^\\s*15\\s+", c(23, 1, 1, 0.5383, 0.0749, 0.3821, 0.6712), tol = 5e-4, label = "full t=15")
  expect_manual_row_approx(full, "^\\s*16\\s+", c(21, 1, 0, 0.5127, 0.0756, 0.3570, 0.6483), tol = 5e-4, label = "full t=16")
  expect_manual_row_approx(full, "^\\s*17\\s+", c(20, 1, 1, 0.4870, 0.0761, 0.3326, 0.6249), tol = 5e-4, label = "full t=17")
  expect_manual_row_approx(full, "^\\s*19\\s+", c(18, 0, 2, 0.4870, 0.0761, 0.3326, 0.6249), tol = 5e-4, label = "full t=19")
  expect_manual_row_approx(full, "^\\s*20\\s+", c(16, 0, 1, 0.4870, 0.0761, 0.3326, 0.6249), tol = 5e-4, label = "full t=20")
  expect_manual_row_approx(full, "^\\s*22\\s+", c(15, 2, 0, 0.4221, 0.0786, 0.2680, 0.5684), tol = 5e-4, label = "full t=22")
  expect_manual_row_approx(full, "^\\s*23\\s+", c(13, 2, 0, 0.3572, 0.0788, 0.2087, 0.5083), tol = 5e-4, label = "full t=23")
  expect_manual_row_approx(full, "^\\s*24\\s+", c(11, 1, 0, 0.3247, 0.0780, 0.1809, 0.4771), tol = 5e-4, label = "full t=24")
  expect_manual_row_approx(full, "^\\s*25\\s+", c(10, 1, 1, 0.2922, 0.0767, 0.1543, 0.4449), tol = 5e-4, label = "full t=25")
  expect_manual_row_approx(full, "^\\s*28\\s+", c(8, 1, 1, 0.2557, 0.0753, 0.1247, 0.4093), tol = 5e-4, label = "full t=28")
  expect_manual_row_approx(full, "^\\s*32\\s+", c(6, 0, 2, 0.2557, 0.0753, 0.1247, 0.4093), tol = 5e-4, label = "full t=32")
  expect_manual_row_approx(full, "^\\s*33\\s+", c(4, 1, 0, 0.1918, 0.0791, 0.0676, 0.3634), tol = 5e-4, label = "full t=33")
  expect_manual_row_approx(full, "^\\s*34\\s+", c(3, 0, 1, 0.1918, 0.0791, 0.0676, 0.3634), tol = 5e-4, label = "full t=34")
  expect_manual_row_approx(full, "^\\s*35\\s+", c(2, 0, 1, 0.1918, 0.0791, 0.0676, 0.3634), tol = 5e-4, label = "full t=35")
  expect_manual_row_approx(full, "^\\s*39\\s+", c(1, 0, 1, 0.1918, 0.0791, 0.0676, 0.3634), tol = 5e-4, label = "full t=39")

  plots <- c("drug2_s_drug.svg", "drug2_adj50.svg", "drug2_age50.svg", "drug2_lost.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, c("drug2_s_drug.svg", "drug2_adj50.svg", "drug2_lost.svg"))
})
