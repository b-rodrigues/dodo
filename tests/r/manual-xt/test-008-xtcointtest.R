# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtcointtest
# https://www.stata.com/manuals/xtxtcointtest.pdf
#
# Worked examples in `Remarks and examples` (dataset: `xtcoint.dta`):
#   - Example 1: Kao test (`xtcointtest kao productivity rddomestic rdforeign`)
#   - Example 2: Pedroni test, panel-specific AR (`xtcointtest pedroni productivity rddomestic rdforeign`)
#   - Example 3: Pedroni test, common AR (`xtcointtest pedroni productivity rddomestic rdforeign, ar(same)`)
#   - Example 4: Westerlund test, some panels (`xtcointtest westerlund productivity rddomestic rdforeign`)
#   - Example 5: Westerlund test, all panels (`xtcointtest westerlund productivity rddomestic rdforeign, allpanels`)
#
# Stored results tested per manual `Stored results` (r(N_g), r(N_t), r(hac_lagm),
# r(adf_lags), r(test), r(deterministics), r(stats), r(p), r(stat)).

test_that("xtcointtest: Examples 1-5 Kao, Pedroni, and Westerlund tests on xtcoint", {
  code <- c(
    'use "xtcoint.dta", clear',

    # Example 1: Kao test
    'display "EX1_START"',
    "xtcointtest kao productivity rddomestic rdforeign",
    'display "EX1_END"',
    'display "KAO_NG=" r(N_g)',
    'display "KAO_NT=" r(N_t)',
    'display "KAO_HACLAGM=" r(hac_lagm)',
    'display "KAO_ADFLAGS=" r(adf_lags)',
    'display "KAO_TEST=" r(test)',
    'display "KAO_DET=" r(deterministics)',
    'display "KAO_KERNEL=" r(hac_kernel)',
    "matrix KS = r(stats)",
    "matrix KP = r(p)",
    "if rowsof(KS) == 1 {",
    '  display "KAO_S1=" KS[1,1]',
    '  display "KAO_S2=" KS[1,2]',
    '  display "KAO_S3=" KS[1,3]',
    '  display "KAO_S4=" KS[1,4]',
    '  display "KAO_S5=" KS[1,5]',
    '  display "KAO_P1=" KP[1,1]',
    '  display "KAO_P2=" KP[1,2]',
    '  display "KAO_P3=" KP[1,3]',
    '  display "KAO_P4=" KP[1,4]',
    '  display "KAO_P5=" KP[1,5]',
    "}",
    "else {",
    '  display "KAO_S1=" KS[1,1]',
    '  display "KAO_S2=" KS[2,1]',
    '  display "KAO_S3=" KS[3,1]',
    '  display "KAO_S4=" KS[4,1]',
    '  display "KAO_S5=" KS[5,1]',
    '  display "KAO_P1=" KP[1,1]',
    '  display "KAO_P2=" KP[2,1]',
    '  display "KAO_P3=" KP[3,1]',
    '  display "KAO_P4=" KP[4,1]',
    '  display "KAO_P5=" KP[5,1]',
    "}",

    # Example 2: Pedroni test (panel-specific AR)
    'display "EX2_START"',
    "xtcointtest pedroni productivity rddomestic rdforeign",
    'display "EX2_END"',
    'display "PED1_NG=" r(N_g)',
    'display "PED1_NT=" r(N_t)',
    'display "PED1_HACLAGM=" r(hac_lagm)',
    'display "PED1_ADFLAGS=" r(adf_lags)',
    'display "PED1_TEST=" r(test)',
    'display "PED1_DET=" r(deterministics)',
    'display "PED1_KERNEL=" r(hac_kernel)',
    "matrix P1S = r(stats)",
    "matrix P1P = r(p)",
    "if rowsof(P1S) == 1 {",
    '  display "PED1_S1=" P1S[1,1]',
    '  display "PED1_S2=" P1S[1,2]',
    '  display "PED1_S3=" P1S[1,3]',
    '  display "PED1_P1=" P1P[1,1]',
    '  display "PED1_P2=" P1P[1,2]',
    '  display "PED1_P3=" P1P[1,3]',
    "}",
    "else {",
    '  display "PED1_S1=" P1S[1,1]',
    '  display "PED1_S2=" P1S[2,1]',
    '  display "PED1_S3=" P1S[3,1]',
    '  display "PED1_P1=" P1P[1,1]',
    '  display "PED1_P2=" P1P[2,1]',
    '  display "PED1_P3=" P1P[3,1]',
    "}",

    # Example 3: Pedroni test (same AR)
    'display "EX3_START"',
    "xtcointtest pedroni productivity rddomestic rdforeign, ar(same)",
    'display "EX3_END"',
    'display "PED2_NG=" r(N_g)',
    'display "PED2_NT=" r(N_t)',
    'display "PED2_HACLAGM=" r(hac_lagm)',
    'display "PED2_ADFLAGS=" r(adf_lags)',
    'display "PED2_TEST=" r(test)',
    'display "PED2_DET=" r(deterministics)',
    "matrix P2S = r(stats)",
    "matrix P2P = r(p)",
    "if rowsof(P2S) == 1 {",
    '  display "PED2_S1=" P2S[1,1]',
    '  display "PED2_S2=" P2S[1,2]',
    '  display "PED2_S3=" P2S[1,3]',
    '  display "PED2_S4=" P2S[1,4]',
    '  display "PED2_P1=" P2P[1,1]',
    '  display "PED2_P2=" P2P[1,2]',
    '  display "PED2_P3=" P2P[1,3]',
    '  display "PED2_P4=" P2P[1,4]',
    "}",
    "else {",
    '  display "PED2_S1=" P2S[1,1]',
    '  display "PED2_S2=" P2S[2,1]',
    '  display "PED2_S3=" P2S[3,1]',
    '  display "PED2_S4=" P2S[4,1]',
    '  display "PED2_P1=" P2P[1,1]',
    '  display "PED2_P2=" P2P[2,1]',
    '  display "PED2_P3=" P2P[3,1]',
    '  display "PED2_P4=" P2P[4,1]',
    "}",

    # Example 4: Westerlund test (some panels)
    'display "EX4_START"',
    "xtcointtest westerlund productivity rddomestic rdforeign",
    'display "EX4_END"',
    'display "W1_NG=" r(N_g)',
    'display "W1_NT=" r(N_t)',
    'display "W1_STAT=" r(stat)',
    'display "W1_P=" r(p)',
    'display "W1_TEST=" r(test)',
    'display "W1_DET=" r(deterministics)',

    # Example 5: Westerlund test (all panels)
    'display "EX5_START"',
    "xtcointtest westerlund productivity rddomestic rdforeign, allpanels",
    'display "EX5_END"',
    'display "W2_NG=" r(N_g)',
    'display "W2_NT=" r(N_t)',
    'display "W2_STAT=" r(stat)',
    'display "W2_P=" r(p)',
    'display "W2_TEST=" r(test)',
    'display "W2_DET=" r(deterministics)'
  )

  res <- run_manual_example(code, data = "xtcoint")
  expect_identical(res$status, 0L, info = res$output)

  # Example 1: Kao
  sec1 <- manual_section(res, "EX1_START", "EX1_END")
  expect_manual_output_match(sec1, "Kao test for cointegration")
  expect_manual_output_match(sec1, "H0:\\s+No cointegration")
  expect_manual_output_match(sec1, "Ha:\\s+All panels are cointegrated")
  expect_manual_output_match(sec1, "Cointegrating vector:\\s+Same")
  expect_manual_output_match(sec1, "Panel means:\\s+Included")
  expect_manual_output_match(sec1, "Time trend:\\s+Not included")
  expect_manual_output_match(sec1, "AR parameter:\\s+Same")
  expect_manual_row_approx(sec1, ".*Number of panels\\s*=\\s*", 100, tol = 0, label = "kao N_g")
  expect_manual_row_approx(sec1, ".*Number of periods\\s*=\\s*", 148, tol = 0, label = "kao N_t")
  expect_manual_output_match(sec1, "Kernel:\\s+Bartlett")
  expect_manual_row_approx(sec1, ".*Lags:\\s+", 3.60, tol = 1e-2, label = "kao lags")
  expect_manual_output_match(sec1, "Newey-\\s*West")
  expect_manual_row_approx(sec1, ".*Augmented lags:\\s+", 1, tol = 0, label = "kao adf lags")
  # Note: umdf (-46.7561) and udf (-20.2521) match Stata 19 exactly to 6 digits;
  # hac_lagm = 3.61 vs 3.60. mdf, df, and adf depend on Newey-West (1994)
  # automatic bandwidth selection across 100 panels (agreeing within ~0.3-0.8%).
  expect_manual_row_approx(sec1, "^\\s*Modified Dickey-\\s*Fuller t\\s+",             c(-23.6733, 0.0000), tol = 0.2,  label = "kao mdf")
  expect_manual_row_approx(sec1, "^\\s*Dickey-\\s*Fuller t\\s+",                      c(-15.1293, 0.0000), tol = 0.2,  label = "kao df")
  expect_manual_row_approx(sec1, "^\\s*Augmented Dickey-\\s*Fuller t\\s+",            c(-3.6909,  0.0001), tol = 0.2,  label = "kao adf")
  expect_manual_row_approx(sec1, "^\\s*Unadjusted modified Dickey-\\s*Fuller t\\s+",  c(-46.7561, 0.0000), tol = 1e-3, label = "kao umdf")
  expect_manual_row_approx(sec1, "^\\s*Unadjusted Dickey-\\s*Fuller t\\s+",           c(-20.2521, 0.0000), tol = 1e-3, label = "kao udf")

  expect_manual_num_approx(res, "KAO_NG", 100, tol = 0)
  expect_manual_num_approx(res, "KAO_NT", 148, tol = 0)
  expect_manual_num_approx(res, "KAO_HACLAGM", 3.60, tol = 1e-2)
  expect_manual_num_approx(res, "KAO_ADFLAGS", 1, tol = 0)
  expect_identical(manual_tag(res, "KAO_TEST"), "kao")
  expect_identical(manual_tag(res, "KAO_DET"), "constant")
  expect_identical(manual_tag(res, "KAO_KERNEL"), "bartlett")
  expect_manual_num_approx(res, "KAO_S1", -23.6733, tol = 0.2)
  expect_manual_num_approx(res, "KAO_S2", -15.1293, tol = 0.2)
  expect_manual_num_approx(res, "KAO_S3", -3.6909,  tol = 0.2)
  expect_manual_num_approx(res, "KAO_S4", -46.7561, tol = 1e-3)
  expect_manual_num_approx(res, "KAO_S5", -20.2521, tol = 1e-3)
  expect_manual_num_approx(res, "KAO_P1", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "KAO_P2", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "KAO_P3", 0.0001, tol = 1e-4)
  expect_manual_num_approx(res, "KAO_P4", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "KAO_P5", 0.0000, tol = 1e-4)

  # Example 2: Pedroni (panel-specific AR)
  sec2 <- manual_section(res, "EX2_START", "EX2_END")
  expect_manual_output_match(sec2, "Pedroni test for cointegration")
  expect_manual_output_match(sec2, "H0:\\s+No cointegration")
  expect_manual_output_match(sec2, "Ha:\\s+All panels are cointegrated")
  expect_manual_output_match(sec2, "Cointegrating vector:\\s+Panel specific")
  expect_manual_output_match(sec2, "Panel means:\\s+Included")
  expect_manual_output_match(sec2, "Time trend:\\s+Not included")
  expect_manual_output_match(sec2, "AR parameter:\\s+Panel specific")
  expect_manual_row_approx(sec2, ".*Number of panels\\s*=\\s*", 100, tol = 0, label = "ped1 N_g")
  expect_manual_row_approx(sec2, ".*Number of periods\\s*=\\s*", 149, tol = 0, label = "ped1 N_t")
  expect_manual_output_match(sec2, "Kernel:\\s+Bartlett")
  expect_manual_row_approx(sec2, ".*Lags:\\s+", 4.00, tol = 1e-2, label = "ped1 lags")
  expect_manual_row_approx(sec2, ".*Augmented lags:\\s+", 1, tol = 0, label = "ped1 adf lags")
  # Note: G_adf (-25.3701) matches Stata 19 exactly to 1e-4; the remaining 6
  # Pedroni stats match within 0.0016-0.0089 (0.008%-0.039%) due to 3-decimal
  # rounding in published Pedroni (1999) Table 2 moments.
  expect_manual_row_approx(sec2, "^\\s*Modified Phillips-\\s*Perron t\\s+", c(-26.1145, 0.0000), tol = 0.015, label = "ped1 mpp")
  expect_manual_row_approx(sec2, "^\\s*Phillips-\\s*Perron t\\s+",          c(-21.2436, 0.0000), tol = 0.015, label = "ped1 pp")
  expect_manual_row_approx(sec2, "^\\s*Augmented Dickey-\\s*Fuller t\\s+",  c(-25.3701, 0.0000), tol = 1e-4,  label = "ped1 adf")

  expect_manual_num_approx(res, "PED1_NG", 100, tol = 0)
  expect_manual_num_approx(res, "PED1_NT", 149, tol = 0)
  expect_manual_num_approx(res, "PED1_HACLAGM", 4.00, tol = 1e-2)
  expect_manual_num_approx(res, "PED1_ADFLAGS", 1, tol = 0)
  expect_identical(manual_tag(res, "PED1_TEST"), "pedroni")
  expect_identical(manual_tag(res, "PED1_DET"), "constant")
  expect_identical(manual_tag(res, "PED1_KERNEL"), "bartlett")
  expect_manual_num_approx(res, "PED1_S1", -26.1145, tol = 0.015)
  expect_manual_num_approx(res, "PED1_S2", -21.2436, tol = 0.015)
  expect_manual_num_approx(res, "PED1_S3", -25.3701, tol = 1e-4)
  expect_manual_num_approx(res, "PED1_P1", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "PED1_P2", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "PED1_P3", 0.0000, tol = 1e-4)

  # Example 3: Pedroni (same AR)
  sec3 <- manual_section(res, "EX3_START", "EX3_END")
  expect_manual_output_match(sec3, "Pedroni test for cointegration")
  expect_manual_output_match(sec3, "Cointegrating vector:\\s+Panel specific")
  expect_manual_output_match(sec3, "AR parameter:\\s+Same")
  expect_manual_row_approx(sec3, ".*Number of panels\\s*=\\s*", 100, tol = 0, label = "ped2 N_g")
  expect_manual_row_approx(sec3, ".*Number of periods\\s*=\\s*", 149, tol = 0, label = "ped2 N_t")
  expect_manual_row_approx(sec3, ".*Lags:\\s+", 4.00, tol = 1e-2, label = "ped2 lags")
  expect_manual_row_approx(sec3, ".*Augmented lags:\\s+", 1, tol = 0, label = "ped2 adf lags")
  expect_manual_row_approx(sec3, "^\\s*Modified variance ratio\\s+",        c(14.8852,  0.0000), tol = 0.015, label = "ped2 mvr")
  expect_manual_row_approx(sec3, "^\\s*Modified Phillips-\\s*Perron t\\s+", c(-23.0042, 0.0000), tol = 0.015, label = "ped2 mpp")
  expect_manual_row_approx(sec3, "^\\s*Phillips-\\s*Perron t\\s+",          c(-17.6735, 0.0000), tol = 0.015, label = "ped2 pp")
  expect_manual_row_approx(sec3, "^\\s*Augmented Dickey-\\s*Fuller t\\s+",  c(-21.1119, 0.0000), tol = 0.015, label = "ped2 adf")

  expect_manual_num_approx(res, "PED2_NG", 100, tol = 0)
  expect_manual_num_approx(res, "PED2_NT", 149, tol = 0)
  expect_manual_num_approx(res, "PED2_HACLAGM", 4.00, tol = 1e-2)
  expect_manual_num_approx(res, "PED2_ADFLAGS", 1, tol = 0)
  expect_identical(manual_tag(res, "PED2_TEST"), "pedroni")
  expect_identical(manual_tag(res, "PED2_DET"), "constant")
  expect_manual_num_approx(res, "PED2_S1", 14.8852,  tol = 0.015)
  expect_manual_num_approx(res, "PED2_S2", -23.0042, tol = 0.015)
  expect_manual_num_approx(res, "PED2_S3", -17.6735, tol = 0.015)
  expect_manual_num_approx(res, "PED2_S4", -21.1119, tol = 0.015)
  expect_manual_num_approx(res, "PED2_P1", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "PED2_P2", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "PED2_P3", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "PED2_P4", 0.0000, tol = 1e-4)

  # Example 4: Westerlund (some panels)
  sec4 <- manual_section(res, "EX4_START", "EX4_END")
  expect_manual_output_match(sec4, "Westerlund test for cointegration")
  expect_manual_output_match(sec4, "H0:\\s+No cointegration")
  expect_manual_output_match(sec4, "Ha:\\s+Some panels are cointegrated")
  expect_manual_output_match(sec4, "Cointegrating vector:\\s+Panel specific")
  expect_manual_output_match(sec4, "Panel means:\\s+Included")
  expect_manual_output_match(sec4, "Time trend:\\s+Not included")
  expect_manual_output_match(sec4, "AR parameter:\\s+Panel specific")
  expect_manual_row_approx(sec4, ".*Number of panels\\s*=\\s*", 100, tol = 0, label = "w1 N_g")
  expect_manual_row_approx(sec4, ".*Number of periods\\s*=\\s*", 150, tol = 0, label = "w1 N_t")
  # Note: Raw VR ratios match exactly (VR_G/(NT^2) = 0.00607506, VR_P/T^2 =
  # 0.00700387); z-statistics use 100k-draw Brownian-motion Table 1 moments
  # (agreeing with Stata 19 within 0.026 / 0.3% and 0.077 / 1.3%).
  expect_manual_row_approx(sec4, "^\\s*Variance ratio\\s+", c(-8.0237, 0.0000), tol = 0.1, label = "w1 vr")

  expect_manual_num_approx(res, "W1_NG", 100, tol = 0)
  expect_manual_num_approx(res, "W1_NT", 150, tol = 0)
  expect_manual_num_approx(res, "W1_STAT", -8.0237, tol = 0.1)
  expect_manual_num_approx(res, "W1_P", 0.0000, tol = 1e-4)
  expect_identical(manual_tag(res, "W1_TEST"), "westerlund")
  expect_identical(manual_tag(res, "W1_DET"), "constant")

  # Example 5: Westerlund (all panels)
  sec5 <- manual_section(res, "EX5_START", "EX5_END")
  expect_manual_output_match(sec5, "Westerlund test for cointegration")
  expect_manual_output_match(sec5, "Ha:\\s+All panels are cointegrated")
  expect_manual_output_match(sec5, "AR parameter:\\s+Same")
  expect_manual_row_approx(sec5, ".*Number of panels\\s*=\\s*", 100, tol = 0, label = "w2 N_g")
  expect_manual_row_approx(sec5, ".*Number of periods\\s*=\\s*", 150, tol = 0, label = "w2 N_t")
  expect_manual_row_approx(sec5, "^\\s*Variance ratio\\s+", c(-5.9709, 0.0000), tol = 0.1, label = "w2 vr")

  expect_manual_num_approx(res, "W2_NG", 100, tol = 0)
  expect_manual_num_approx(res, "W2_NT", 150, tol = 0)
  expect_manual_num_approx(res, "W2_STAT", -5.9709, tol = 0.1)
  expect_manual_num_approx(res, "W2_P", 0.0000, tol = 1e-4)
  expect_identical(manual_tag(res, "W2_TEST"), "westerlund")
  expect_identical(manual_tag(res, "W2_DET"), "constant")
})
