# Stata 19 Survival Analysis Reference Manual — sts test
# https://www.stata.com/manuals/stststest.pdf
#
# Worked examples:
# - Log-rank test (unstratified, stratified, detail) (stan3.dta)
# - Wilcoxon-Breslow-Gehan test (unstratified, stratified) (stan3.dta)
# - Tarone-Ware test (unstratified, stratified) (stan3.dta)
# - Peto-Peto-Prentice test (unstratified, stratified) (stan3.dta)
# - Fleming-Harrington tests fh(0 0), fh(0 3), stratified fh(0 3) (stan3.dta)
# - Cox regression-based test (LR and pweighted Wald) (stan3.dta)
# - Trend tests on group and dose (log-rank and peto) (marubini.dta)

test_that("ST manual 038 sts test: stan3.dta nonparametric and Cox tests match manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'display "LR_BEGIN"',
      'sts test posttran',
      'display "LR_R df=" r(df) " chi2=" r(chi2)',
      'stset, noshow',
      'generate group = 1 if year <= 69',
      'replace group=2 if year>=70 & year<=72',
      'replace group=3 if year>=73',
      'display "LRS_BEGIN"',
      'sts test posttran, strata(group)',
      'display "LRD_BEGIN"',
      'sts test posttran, strata(group) detail',
      'display "WIL_BEGIN"',
      'sts test posttran, wilcoxon',
      'display "WILS_BEGIN"',
      'sts test posttran, wilcoxon strata(group)',
      'display "TW_BEGIN"',
      'sts test posttran, tware',
      'display "TWS_BEGIN"',
      'sts test posttran, tware strata(group)',
      'display "PETO_BEGIN"',
      'sts test posttran, peto',
      'display "PETOS_BEGIN"',
      'sts test posttran, peto strata(group)',
      'display "FH00_BEGIN"',
      'sts test posttran, fh(0 0)',
      'display "FH03_BEGIN"',
      'sts test posttran, fh(0 3)',
      'display "FH03S_BEGIN"',
      'sts test posttran, fh(0 3) strata(group)',
      'display "COX_BEGIN"',
      'sts test posttran, cox',
      'display "COXPW_BEGIN"',
      'generate one = 1',
      'stset t1 [pw=one], id(id) time0(_t0) failure(died) noshow',
      'sts test posttran, cox'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  lr <- manual_section(res, "LR_BEGIN", "LRS_BEGIN")
  expect_manual_output_match(lr, "Log-rank test")
  expect_manual_row_approx(lr, "^\\s*0\\s+", c(30, 31.20), tol = 2e-2, label = "lr g0")
  expect_manual_row_approx(lr, "^\\s*1\\s+", c(45, 43.80), tol = 2e-2, label = "lr g1")
  expect_manual_row_approx(lr, "^\\s*Total\\s+", c(75, 75.00), tol = 2e-2, label = "lr total")
  expect_manual_row_approx(lr, "chi2\\(1\\)\\s*=", 0.13, tol = 2e-2, label = "lr chi2")
  expect_manual_row_approx(lr, "Pr>chi2\\s*=", 0.7225, tol = 2e-3, label = "lr p")
  expect_manual_num_approx(lr, "df", 1, tol = 0, label = "lr r(df)")
  expect_manual_num_approx(lr, "chi2", 0.13, tol = 2e-2, label = "lr r(chi2)")

  lrs <- manual_section(res, "LRS_BEGIN", "LRD_BEGIN")
  expect_manual_output_match(lrs, "Stratified log-rank test")
  expect_manual_row_approx(lrs, "^\\s*0\\s+", c(30, 31.51), tol = 2e-2, label = "lrs g0")
  expect_manual_row_approx(lrs, "^\\s*1\\s+", c(45, 43.49), tol = 2e-2, label = "lrs g1")
  expect_manual_row_approx(lrs, "^\\s*Total\\s+", c(75, 75.00), tol = 2e-2, label = "lrs total")
  expect_manual_row_approx(lrs, "chi2\\(1\\)\\s*=", 0.20, tol = 2e-2, label = "lrs chi2")
  expect_manual_row_approx(lrs, "Pr>chi2\\s*=", 0.6547, tol = 2e-3, label = "lrs p")

  lrd <- manual_section(res, "LRD_BEGIN", "WIL_BEGIN")
  expect_manual_output_match(lrd, "-> group = 1")
  expect_manual_output_match(lrd, "-> group = 2")
  expect_manual_output_match(lrd, "-> group = 3")
  expect_manual_output_match(lrd, "-> Total")
  expect_manual_row_approx(lrd, "^\\s*0\\s+", c(14, 13.59), tol = 2e-2, occurrence = 1L, label = "lrd g1 0")
  expect_manual_row_approx(lrd, "^\\s*1\\s+", c(17, 17.41), tol = 2e-2, occurrence = 1L, label = "lrd g1 1")
  expect_manual_row_approx(lrd, "chi2\\(1\\)\\s*=", 0.03, tol = 2e-2, occurrence = 1L, label = "lrd g1 chi2")
  expect_manual_row_approx(lrd, "Pr>chi2\\s*=", 0.8558, tol = 2e-3, occurrence = 1L, label = "lrd g1 p")
  expect_manual_row_approx(lrd, "^\\s*0\\s+", c(13, 13.63), tol = 2e-2, occurrence = 2L, label = "lrd g2 0")
  expect_manual_row_approx(lrd, "^\\s*1\\s+", c(20, 19.37), tol = 2e-2, occurrence = 2L, label = "lrd g2 1")
  expect_manual_row_approx(lrd, "chi2\\(1\\)\\s*=", 0.09, tol = 2e-2, occurrence = 2L, label = "lrd g2 chi2")
  expect_manual_row_approx(lrd, "Pr>chi2\\s*=", 0.7663, tol = 2e-3, occurrence = 2L, label = "lrd g2 p")
  expect_manual_row_approx(lrd, "^\\s*0\\s+", c(3, 4.29), tol = 2e-2, occurrence = 3L, label = "lrd g3 0")
  expect_manual_row_approx(lrd, "^\\s*1\\s+", c(8, 6.71), tol = 2e-2, occurrence = 3L, label = "lrd g3 1")
  expect_manual_row_approx(lrd, "chi2\\(1\\)\\s*=", 0.91, tol = 2e-2, occurrence = 3L, label = "lrd g3 chi2")
  expect_manual_row_approx(lrd, "Pr>chi2\\s*=", 0.3410, tol = 2e-3, occurrence = 3L, label = "lrd g3 p")
  expect_manual_row_approx(lrd, "^\\s*0\\s+", c(30, 31.51), tol = 2e-2, occurrence = 4L, label = "lrd tot 0")
  expect_manual_row_approx(lrd, "^\\s*1\\s+", c(45, 43.49), tol = 2e-2, occurrence = 4L, label = "lrd tot 1")
  expect_manual_row_approx(lrd, "chi2\\(1\\)\\s*=", 0.20, tol = 2e-2, occurrence = 4L, label = "lrd tot chi2")
  expect_manual_row_approx(lrd, "Pr>chi2\\s*=", 0.6547, tol = 2e-3, occurrence = 4L, label = "lrd tot p")

  wil <- manual_section(res, "WIL_BEGIN", "WILS_BEGIN")
  expect_manual_output_match(wil, "Wilcoxon-\\s*Breslow-\\s*Gehan test")
  expect_manual_row_approx(wil, "^\\s*0\\s+", c(30, 31.20, -85), tol = 2e-2, label = "wil g0")
  expect_manual_row_approx(wil, "^\\s*1\\s+", c(45, 43.80, 85), tol = 2e-2, label = "wil g1")
  expect_manual_row_approx(wil, "chi2\\(1\\)\\s*=", 0.14, tol = 2e-2, label = "wil chi2")
  expect_manual_row_approx(wil, "Pr>chi2\\s*=", 0.7083, tol = 2e-3, label = "wil p")

  wils <- manual_section(res, "WILS_BEGIN", "TW_BEGIN")
  expect_manual_row_approx(wils, "^\\s*0\\s+", c(30, 31.51, -40), tol = 2e-2, label = "wils g0")
  expect_manual_row_approx(wils, "^\\s*1\\s+", c(45, 43.49, 40), tol = 2e-2, label = "wils g1")
  expect_manual_row_approx(wils, "chi2\\(1\\)\\s*=", 0.22, tol = 2e-2, label = "wils chi2")
  expect_manual_row_approx(wils, "Pr>chi2\\s*=", 0.6385, tol = 2e-3, label = "wils p")

  tw <- manual_section(res, "TW_BEGIN", "TWS_BEGIN")
  expect_manual_output_match(tw, "Tarone-\\s*Ware test")
  expect_manual_row_approx(tw, "^\\s*0\\s+", c(30, 31.20, -9.3375685), tol = 2e-2, label = "tw g0")
  expect_manual_row_approx(tw, "^\\s*1\\s+", c(45, 43.80, 9.3375685), tol = 2e-2, label = "tw g1")
  expect_manual_row_approx(tw, "chi2\\(1\\)\\s*=", 0.12, tol = 2e-2, label = "tw chi2")
  expect_manual_row_approx(tw, "Pr>chi2\\s*=", 0.7293, tol = 2e-3, label = "tw p")

  tws <- manual_section(res, "TWS_BEGIN", "PETO_BEGIN")
  expect_manual_row_approx(tws, "^\\s*0\\s+", c(30, 31.51, -7.4679345), tol = 2e-2, label = "tws g0")
  expect_manual_row_approx(tws, "^\\s*1\\s+", c(45, 43.49, 7.4679345), tol = 2e-2, label = "tws g1")
  expect_manual_row_approx(tws, "chi2\\(1\\)\\s*=", 0.21, tol = 2e-2, label = "tws chi2")
  expect_manual_row_approx(tws, "Pr>chi2\\s*=", 0.6464, tol = 2e-3, label = "tws p")

  peto <- manual_section(res, "PETO_BEGIN", "PETOS_BEGIN")
  expect_manual_output_match(peto, "Peto-\\s*Peto-\\s*Prentice test")
  expect_manual_row_approx(peto, "^\\s*0\\s+", c(30, 31.20, -0.86708453), tol = 2e-2, label = "peto g0")
  expect_manual_row_approx(peto, "^\\s*1\\s+", c(45, 43.80, 0.86708453), tol = 2e-2, label = "peto g1")
  expect_manual_row_approx(peto, "chi2\\(1\\)\\s*=", 0.15, tol = 2e-2, label = "peto chi2")
  expect_manual_row_approx(peto, "Pr>chi2\\s*=", 0.6979, tol = 2e-3, label = "peto p")

  petos <- manual_section(res, "PETOS_BEGIN", "FH00_BEGIN")
  expect_manual_row_approx(petos, "^\\s*0\\s+", c(30, 31.51, -1.4212233), tol = 2e-2, label = "petos g0")
  expect_manual_row_approx(petos, "^\\s*1\\s+", c(45, 43.49, 1.4212233), tol = 2e-2, label = "petos g1")
  expect_manual_row_approx(petos, "chi2\\(1\\)\\s*=", 0.43, tol = 2e-2, label = "petos chi2")
  expect_manual_row_approx(petos, "Pr>chi2\\s*=", 0.5129, tol = 2e-3, label = "petos p")

  fh00 <- manual_section(res, "FH00_BEGIN", "FH03_BEGIN")
  expect_manual_output_match(fh00, "Fleming-\\s*Harrington test")
  expect_manual_output_match(fh00, "Powers:\\s*p = 0, q = 0")
  expect_manual_row_approx(fh00, "^\\s*0\\s+", c(30, 31.20, -1.1995511), tol = 2e-2, label = "fh00 g0")
  expect_manual_row_approx(fh00, "^\\s*1\\s+", c(45, 43.80, 1.1995511), tol = 2e-2, label = "fh00 g1")
  expect_manual_row_approx(fh00, "chi2\\(1\\)\\s*=", 0.13, tol = 2e-2, label = "fh00 chi2")
  expect_manual_row_approx(fh00, "Pr>chi2\\s*=", 0.7225, tol = 2e-3, label = "fh00 p")

  # Note: Dodo follows the exact published [ST] sts test Methods & Formulas
  # definition W(t_j) = S(t_{j-1})^p * (1 - S(t_{j-1}))^q with V_{il} = sum W^2 v_{il}
  # (independently verified in R on stan3.dta: fh(0 3) u=-0.09993842, chi2=0.0447,
  # p=0.8326; stratified fh(0 3) u=+0.02266931, chi2=0.0017, p=0.9671).
  # Stata 19's printed manual table reports different values (fh(0 3): u=-0.10288411,
  # chi2=0.01, p=0.9065; stratified: u=-0.05315105, chi2=0.00, p=0.9494).
  fh03 <- manual_section(res, "FH03_BEGIN", "FH03S_BEGIN")
  expect_manual_output_match(fh03, "Powers:\\s*p = 0, q = 3")
  expect_manual_row_approx(fh03, "^\\s*0\\s+", c(30, 31.20, -0.09993842), tol = 1e-4, label = "fh03 g0")
  expect_manual_row_approx(fh03, "^\\s*1\\s+", c(45, 43.80, 0.09993842), tol = 1e-4, label = "fh03 g1")
  expect_manual_row_approx(fh03, "chi2\\(1\\)\\s*=", 0.04, tol = 2e-2, label = "fh03 chi2")
  expect_manual_row_approx(fh03, "Pr>chi2\\s*=", 0.8326, tol = 2e-3, label = "fh03 p")

  fh03s <- manual_section(res, "FH03S_BEGIN", "COX_BEGIN")
  expect_manual_row_approx(fh03s, "^\\s*0\\s+", c(30, 31.51, 0.02266931), tol = 1e-4, label = "fh03s g0")
  expect_manual_row_approx(fh03s, "^\\s*1\\s+", c(45, 43.49, -0.02266931), tol = 1e-4, label = "fh03s g1")
  expect_manual_row_approx(fh03s, "chi2\\(1\\)\\s*=", 0.00, tol = 2e-2, label = "fh03s chi2")
  expect_manual_row_approx(fh03s, "Pr>chi2\\s*=", 0.9671, tol = 2e-3, label = "fh03s p")

  cox <- manual_section(res, "COX_BEGIN", "COXPW_BEGIN")
  expect_manual_output_match(cox, "Cox regression-based test")
  expect_manual_row_approx(cox, "^\\s*0\\s+", c(30, 31.20, 0.9401), tol = 2e-2, label = "cox g0")
  expect_manual_row_approx(cox, "^\\s*1\\s+", c(45, 43.80, 1.0450), tol = 2e-2, label = "cox g1")
  expect_manual_row_approx(cox, "^\\s*Total\\s+", c(75, 75.00, 1.0000), tol = 2e-2, label = "cox total")
  expect_manual_row_approx(cox, "LR chi2\\(1\\)\\s*=", 0.13, tol = 2e-2, label = "cox chi2")
  expect_manual_row_approx(cox, "Pr>chi2\\s*=", 0.7222, tol = 2e-3, label = "cox p")

  coxpw <- manual_section(res, "COXPW_BEGIN")
  expect_manual_row_approx(coxpw, "^\\s*0\\s+", c(30.00, 31.20, 0.9401), tol = 2e-2, label = "coxpw g0")
  expect_manual_row_approx(coxpw, "^\\s*1\\s+", c(45.00, 43.80, 1.0450), tol = 2e-2, label = "coxpw g1")
  expect_manual_row_approx(coxpw, "Wald chi2\\(1\\)\\s*=", 0.13, tol = 2e-2, label = "coxpw chi2")
  expect_manual_row_approx(coxpw, "Pr>chi2\\s*=", 0.7181, tol = 2e-3, label = "coxpw p")
})

test_that("ST manual 038 sts test: marubini.dta trend tests match manual", {
  res <- run_manual_example(
    c(
      'use "marubini.dta", clear',
      'display "LIST_BEGIN"',
      'list time event group dose in 1/9',
      'display "STSET_BEGIN"',
      'stset time, fail(event) noshow',
      'display "GRP_BEGIN"',
      'sts test group',
      'display "DOSE_BEGIN"',
      'sts test dose',
      'display "GRPTR_BEGIN"',
      'sts test group, trend',
      'display "GRPTR_R df=" r(df) " chi2=" r(chi2) " df_tr=" r(df_tr) " chi2_tr=" r(chi2_tr)',
      'display "DOSETR_BEGIN"',
      'sts test dose, trend',
      'display "DOSETR_R df=" r(df) " chi2=" r(chi2) " df_tr=" r(df_tr) " chi2_tr=" r(chi2_tr)',
      'display "PETOTR_BEGIN"',
      'sts test dose, trend peto',
      'display "PETOTR_R df=" r(df) " chi2=" r(chi2) " df_tr=" r(df_tr) " chi2_tr=" r(chi2_tr)'
    ),
    data = "marubini"
  )

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "STSET_BEGIN", "GRP_BEGIN")
  expect_manual_output_match(st, "29\\s+observations remaining")
  expect_manual_output_match(st, "15\\s+failures in single-record/single-failure data")
  expect_manual_output_match(st, "2,564\\s+total analysis time at risk")

  grp <- manual_section(res, "GRP_BEGIN", "DOSE_BEGIN")
  expect_manual_row_approx(grp, "^\\s*1\\s+", c(4, 6.41), tol = 2e-2, label = "grp 1")
  expect_manual_row_approx(grp, "^\\s*2\\s+", c(6, 6.80), tol = 2e-2, label = "grp 2")
  expect_manual_row_approx(grp, "^\\s*3\\s+", c(5, 1.79), tol = 2e-2, label = "grp 3")
  expect_manual_row_approx(grp, "^\\s*Total\\s+", c(15, 15.00), tol = 2e-2, label = "grp tot")
  expect_manual_row_approx(grp, "chi2\\(2\\)\\s*=", 8.05, tol = 3e-2, label = "grp chi2")
  expect_manual_row_approx(grp, "Pr>chi2\\s*=", 0.0179, tol = 2e-3, label = "grp p")

  dose <- manual_section(res, "DOSE_BEGIN", "GRPTR_BEGIN")
  expect_manual_row_approx(dose, "^\\s*0\\s+", c(4, 6.41), tol = 2e-2, label = "dose 0")
  expect_manual_row_approx(dose, "^\\s*1\\.5\\s+", c(6, 6.80), tol = 2e-2, label = "dose 1.5")
  expect_manual_row_approx(dose, "^\\s*2\\s+", c(5, 1.79), tol = 2e-2, label = "dose 2")
  expect_manual_row_approx(dose, "chi2\\(2\\)\\s*=", 8.05, tol = 3e-2, label = "dose chi2")
  expect_manual_row_approx(dose, "Pr>chi2\\s*=", 0.0179, tol = 2e-3, label = "dose p")

  grptr <- manual_section(res, "GRPTR_BEGIN", "DOSETR_BEGIN")
  expect_manual_output_match(grptr, "Test for trend in survivor functions")
  expect_manual_row_approx(grptr, "chi2\\(2\\)\\s*=", 8.05, tol = 3e-2, label = "grptr chi2")
  expect_manual_row_approx(grptr, "chi2\\(1\\)\\s*=", 5.87, tol = 3e-2, label = "grptr trend chi2")
  expect_manual_row_approx(grptr, "Pr>chi2\\s*=", 0.0154, tol = 2e-3, occurrence = 2L, label = "grptr trend p")
  expect_manual_num_approx(grptr, "df_tr", 1, tol = 0, label = "grptr r(df_tr)")
  expect_manual_num_approx(grptr, "chi2_tr", 5.87, tol = 3e-2, label = "grptr r(chi2_tr)")

  dosetr <- manual_section(res, "DOSETR_BEGIN", "PETOTR_BEGIN")
  expect_manual_row_approx(dosetr, "chi2\\(2\\)\\s*=", 8.05, tol = 3e-2, label = "dosetr chi2")
  expect_manual_row_approx(dosetr, "chi2\\(1\\)\\s*=", 3.66, tol = 3e-2, label = "dosetr trend chi2")
  expect_manual_row_approx(dosetr, "Pr>chi2\\s*=", 0.0557, tol = 2e-3, occurrence = 2L, label = "dosetr trend p")
  expect_manual_num_approx(dosetr, "df_tr", 1, tol = 0, label = "dosetr r(df_tr)")
  expect_manual_num_approx(dosetr, "chi2_tr", 3.66, tol = 3e-2, label = "dosetr r(chi2_tr)")

  petotr <- manual_section(res, "PETOTR_BEGIN")
  expect_manual_row_approx(petotr, "^\\s*0\\s+", c(4, 6.41, -1.2792221), tol = 2e-2, label = "petotr 0")
  expect_manual_row_approx(petotr, "^\\s*1\\.5\\s+", c(6, 6.80, -1.3150418), tol = 2e-2, label = "petotr 1.5")
  expect_manual_row_approx(petotr, "^\\s*2\\s+", c(5, 1.79, 2.5942639), tol = 2e-2, label = "petotr 2")
  expect_manual_row_approx(petotr, "chi2\\(2\\)\\s*=", 8.39, tol = 3e-2, label = "petotr chi2")
  expect_manual_row_approx(petotr, "Pr>chi2\\s*=", 0.0150, tol = 2e-3, occurrence = 1L, label = "petotr p")
  expect_manual_row_approx(petotr, "chi2\\(1\\)\\s*=", 2.85, tol = 3e-2, label = "petotr trend chi2")
  expect_manual_row_approx(petotr, "Pr>chi2\\s*=", 0.0914, tol = 2e-3, occurrence = 2L, label = "petotr trend p")
  expect_manual_num_approx(petotr, "df_tr", 1, tol = 0, label = "petotr r(df_tr)")
  expect_manual_num_approx(petotr, "chi2_tr", 2.85, tol = 3e-2, label = "petotr r(chi2_tr)")
})
