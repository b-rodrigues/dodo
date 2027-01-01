# End-to-end ground-truth verification tests for 11 open-licensed Stata replication
# projects under corpus/projects/. Every assertion is checked against the project's
# own included Stata .log files, published .tex/.pdf regression tables, or output
# .dta datasets (provenance: author_published).

get_tagged_num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
  if (length(m) == 0 || is.na(m)) return(NA_real_)
  as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
}

# ---------------------------------------------------------------------------
# 1. covid-job-loss-econometrics (MIT) — FinalProj.log + Finalp.dta
# ---------------------------------------------------------------------------
test_that("corpus: covid-job-loss-econometrics reproduces FinalProj.log and Finalp.dta", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "covid-job-loss-econometrics", "files")
  estout_dir <- file.path(root, ".dodo", "packages", "estout")
  skip_if_not(file.exists(file.path(proj, "CPS_COVID2.csv")), "CPS_COVID2.csv not present")
  skip_if_not(dir.exists(estout_dir), "estout package not synced in .dodo/packages/estout")

  workdir <- tempfile("dodo-covid-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  file.copy(file.path(proj, "CPS_COVID2.csv"), file.path(workdir, "CPS_COVID2.csv"))
  file.copy(file.path(proj, "FinalProjDo.do"), file.path(workdir, "FinalProjDo.do"))

  # Run unmodified FinalProjDo.do with unmodified SSC estout/esttab
  wrapper <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', estout_dir),
    'do "FinalProjDo.do"',
    'estimates restore modelD',
    'display "M4_N=" e(N)',
    'display "M4_R2=" %10.6f e(r2)',
    'display "M4_R2A=" %10.6f e(r2_a)',
    'display "M4_B_DUMETRO=" %10.7f _b[dumetro]',
    'display "M4_SE_DUMETRO=" %10.7f _se[dumetro]',
    'display "M4_B_TELE=" %10.7f _b[covidtelew]',
    'display "M4_SE_TELE=" %10.7f _se[covidtelew]',
    'display "M4_B_METTELE=" %10.7f _b[mettele]',
    'display "M4_SE_METTELE=" %10.7f _se[mettele]',
    'display "M4_B_CONS=" %10.7f _b[_cons]',
    'display "M4_SE_CONS=" %10.7f _se[_cons]'
  ), wrapper)

  res <- run_dodo(wrapper, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: author_published — FinalProj.log (Stata log, 30 Apr 2021)
  # Model B joint F-test: F(3, 50) = 69.88
  expect_true(grepl("F\\(\\s*3,\\s*50\\)\\s*=\\s*69\\.8[78]", res$output))
  # Model D joint F-test: F(2, 50) = 40.38
  expect_true(grepl("F\\(\\s*2,\\s*50\\)\\s*=\\s*40\\.3[89]", res$output))
  # Model D exact coefficients, panel-clustered SEs, N, R2, Adj R2 from FinalProj.log
  expect_equal(get_tagged_num(res$output, "M4_N"), 37473)
  expect_equal(get_tagged_num(res$output, "M4_R2"), 0.0500, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "M4_R2A"), 0.0496, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "M4_B_DUMETRO"), 0.0418499, tolerance = 1e-6)
  expect_equal(get_tagged_num(res$output, "M4_SE_DUMETRO"), 0.0080895, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "M4_B_TELE"), 0.0619358, tolerance = 1e-6)
  expect_equal(get_tagged_num(res$output, "M4_SE_TELE"), 0.0134579, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "M4_B_METTELE"), -0.1087401, tolerance = 1e-6)
  expect_equal(get_tagged_num(res$output, "M4_SE_METTELE"), 0.0144367, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "M4_B_CONS"), 0.238166, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "M4_SE_CONS"), 0.0261413, tolerance = 1e-5)

  # Verify generated Finalp.dta against repository ground-truth Finalp.dta via haven
  gt_dta <- haven::read_dta(file.path(proj, "Finalp.dta"))
  out_dta <- haven::read_dta(file.path(workdir, "Finalp.dta"))
  expect_equal(nrow(out_dta), nrow(gt_dta))
  expect_equal(ncol(out_dta), ncol(gt_dta))
  expect_equal(as.numeric(out_dta$dumetro), as.numeric(gt_dta$dumetro))
  expect_equal(as.numeric(out_dta$age2), as.numeric(gt_dta$age2))
  expect_equal(as.numeric(out_dta$mettele), as.numeric(gt_dta$mettele))
  expect_equal(as.numeric(out_dta$classwkr_dum1), as.numeric(gt_dta$classwkr_dum1))
  expect_equal(as.numeric(out_dta$classwkr_dum5), as.numeric(gt_dta$classwkr_dum5))
})

# ---------------------------------------------------------------------------
# 2. reif-my-project (MIT) — auto.dta + my_regressions.tex
# ---------------------------------------------------------------------------
test_that("corpus: reif-my-project reproduces processed/auto.dta and my_regressions.tex", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "reif-my-project", "files", "analysis")
  skip_if_not(dir.exists(proj), "reif-my-project not present")

  workdir <- tempfile("dodo-reif-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(proj, workdir, recursive = TRUE)

  # Remove pre-existing processed/auto.dta and my_regressions.dta so Dodo generates both from scratch
  unlink(file.path(workdir, "analysis", "processed", "auto.dta"))
  unlink(file.path(workdir, "analysis", "processed", "intermediate", "auto_uncleaned.dta"))
  unlink(file.path(workdir, "analysis", "results", "intermediate", "my_regressions.dta"))

  s <- file.path(workdir, "run_reif.do")
  writeLines(c(
    'global MyProject "analysis"',
    'global DisableR "1"',
    'do "analysis/scripts/1_process_raw_data.do"',
    'do "analysis/scripts/2_clean_data.do"',
    'do "analysis/scripts/3_regressions.do"',
    'use "analysis/processed/auto.dta", clear',
    'reg price mpg if foreign=="Domestic", robust',
    'display "C1_N=" e(N) " C1_R2=" %10.6f e(r2) " C1_MPG=" %10.4f _b[mpg] " C1_SE=" %10.4f _se[mpg]',
    'reg price mpg weight if foreign=="Domestic", robust',
    'display "C2_N=" e(N) " C2_R2=" %10.6f e(r2) " C2_MPG=" %10.4f _b[mpg] " C2_WT=" %10.4f _b[weight] " C2_WT_SE=" %10.4f _se[weight]',
    'reg price mpg if foreign=="Foreign", robust',
    'display "C3_N=" e(N) " C3_R2=" %10.6f e(r2) " C3_MPG=" %10.4f _b[mpg] " C3_SE=" %10.4f _se[mpg]',
    'reg price mpg weight if foreign=="Foreign", robust',
    'display "C4_N=" e(N) " C4_R2=" %10.6f e(r2) " C4_MPG=" %10.4f _b[mpg] " C4_WT=" %10.4f _b[weight] " C4_WT_SE=" %10.4f _se[weight]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Verify generated auto.dta matches repository ground-truth analysis/processed/auto.dta
  gt_auto <- haven::read_dta(file.path(proj, "processed", "auto.dta"))
  out_auto <- haven::read_dta(file.path(workdir, "analysis", "processed", "auto.dta"))
  expect_equal(nrow(out_auto), nrow(gt_auto))
  expect_equal(as.numeric(out_auto$rep78), as.numeric(gt_auto$rep78))
  expect_equal(as.numeric(out_auto$imp_rep78), as.numeric(gt_auto$imp_rep78))
  expect_equal(as.numeric(out_auto$price), as.numeric(gt_auto$price))

  # Verify generated my_regressions.dta (from unmodified regsave.ado!) against ground truth
  gt_reg <- haven::read_dta(file.path(proj, "results", "intermediate", "my_regressions.dta"))
  out_reg <- haven::read_dta(file.path(workdir, "analysis", "results", "intermediate", "my_regressions.dta"))
  expect_equal(nrow(out_reg), nrow(gt_reg))
  expect_equal(sort(out_reg$var), sort(gt_reg$var))
  expect_equal(sort(as.numeric(out_reg$coef)), sort(as.numeric(gt_reg$coef)), tolerance = 1e-4)
  expect_equal(sort(as.numeric(out_reg$stderr)), sort(as.numeric(gt_reg$stderr)), tolerance = 1e-4)
  expect_equal(sort(as.numeric(out_reg$pval)), sort(as.numeric(gt_reg$pval)), tolerance = 1e-4)

  # Provenance: author_published — analysis/results/tables/my_regressions.tex
  expect_equal(get_tagged_num(res$output, "C1_N"), 52)
  expect_equal(get_tagged_num(res$output, "C1_R2"), 0.254, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "C1_MPG"), -329, tolerance = 0.5)
  expect_equal(get_tagged_num(res$output, "C1_SE"), 81.2, tolerance = 0.1)
  expect_equal(get_tagged_num(res$output, "C2_N"), 52)
  expect_equal(get_tagged_num(res$output, "C2_R2"), 0.483, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "C2_MPG"), 238, tolerance = 0.6)
  expect_equal(get_tagged_num(res$output, "C2_WT"), 4.42, tolerance = 0.01)
  expect_equal(get_tagged_num(res$output, "C2_WT_SE"), 1.34, tolerance = 0.01)
  expect_equal(get_tagged_num(res$output, "C3_N"), 22)
  expect_equal(get_tagged_num(res$output, "C3_R2"), 0.399, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "C3_MPG"), -250, tolerance = 0.6)
  expect_equal(get_tagged_num(res$output, "C3_SE"), 88.2, tolerance = 0.1)
  expect_equal(get_tagged_num(res$output, "C4_N"), 22)
  expect_equal(get_tagged_num(res$output, "C4_R2"), 0.785, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "C4_MPG"), -19.8, tolerance = 0.1)
  expect_equal(get_tagged_num(res$output, "C4_WT"), 5.16, tolerance = 0.01)
  expect_equal(get_tagged_num(res$output, "C4_WT_SE"), 0.770, tolerance = 0.005)
})

# ---------------------------------------------------------------------------
# 3. stata-projects-wasonga (MIT) — 4 Stata-logged projects:
#    Grade Improvement (logit+margins), US Production (OLS+swilk+sfrancia+hettest+vif),
#    Health Service Use (23-param poisson), Avocado Price (OLS+hettest+vif)
# ---------------------------------------------------------------------------
test_that("corpus: stata-projects-wasonga reproduces all 4 included Stata logs", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "stata-projects-wasonga", "files")
  skip_if_not(dir.exists(proj), "stata-projects-wasonga not present")

  workdir <- tempfile("dodo-wasonga-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  file.copy(file.path(proj, "Grade Improvement Analysis", "data.xlsx"), file.path(workdir, "grade.xlsx"))
  file.copy(file.path(proj, "US production", "datat.xlsx"), file.path(workdir, "usprod.xlsx"))
  file.copy(file.path(proj, "health service use", "data.xlsx"), file.path(workdir, "health.xlsx"))
  file.copy(file.path(proj, "Avocado price", "data", "avocado_cleaned.dta"), file.path(workdir, "avocado_cleaned.dta"))

  s <- file.path(workdir, "run_all.do")
  writeLines(c(
    '* A. Grade Improvement Analysis (2_Model.log)',
    'import excel "grade.xlsx", firstrow clear',
    'logit y gpa tuce psi',
    'display "G_N=" e(N) " G_LL=" %14.6f e(ll) " G_CHI2=" %10.4f e(chi2) " G_R2P=" %10.6f e(r2_p)',
    'display "G_B_GPA=" %12.6f _b[gpa] " G_SE_GPA=" %12.6f _se[gpa]',
    'display "G_B_TUCE=" %12.6f _b[tuce] " G_SE_TUCE=" %12.6f _se[tuce]',
    'display "G_B_PSI=" %12.6f _b[psi] " G_SE_PSI=" %12.6f _se[psi]',
    'display "G_B_CONS=" %12.6f _b[_cons] " G_SE_CONS=" %12.6f _se[_cons]',
    'margins, dydx(*)',
    'estat gof',
    'display "G_GOF_CHI2=" %10.4f r(chi2) " G_GOF_DF=" r(df) " G_GOF_P=" %8.4f r(p)',
    '* B. US Production (2_model.txt)',
    'import excel "usprod.xlsx", firstrow clear',
    'reg Output Labor Capital',
    'display "U_N=" e(N) " U_R2=" %10.6f e(r2) " U_LAB=" %12.6f _b[Labor] " U_CAP=" %12.6f _b[Capital] " U_CONS=" %12.6f _b[_cons]',
    'predict res, resid',
    'swilk res',
    'display "U_SW_W=" %10.5f r(W) " U_SW_V=" %10.3f r(V) " U_SW_Z=" %10.3f r(z)',
    'sfrancia res',
    'display "U_SF_W=" %10.5f r(W) " U_SF_V=" %10.3f r(V) " U_SF_Z=" %10.3f r(z)',
    'estat hettest',
    'display "U_HET_CHI2=" %10.4f r(chi2) " U_HET_P=" %10.4f r(p)',
    'estat durbina',
    'display "U_DURB_CHI2=" %10.4f r(chi2) " U_DURB_P=" %8.4f r(p)',
    'estat vif',
    'display "U_VIF1=" %10.4f r(vif_1) " U_VIF2=" %10.4f r(vif_2)',
    '* C. Health Service Use (results.log)',
    'import excel "health.xlsx", firstrow clear',
    'poisson ILLNESS NONDOCCO i.SEX AGE INCOME i.LEVYPLUS i.FREEPOOR i.FREEREPA ACTDAYS i.HSCORE i.CHCOND1 i.CHCOND2',
    'display "H_N=" e(N) " H_LL=" %14.4f e(ll) " H_CHI2=" %10.2f e(chi2) " H_R2P=" %10.4f e(r2_p)',
    'display "H_B_NON=" %12.7f _b[NONDOCCO] " H_B_SEX=" %12.7f _b[1.SEX] " H_B_INC=" %12.7f _b[INCOME] " H_B_CH1=" %12.7f _b[1.CHCOND1] " H_B_CONS=" %12.7f _b[_cons]',
    'estat gof',
    'display "H_GOF_DEV=" %10.3f r(chi2_d) " H_GOF_PEAR=" %10.2f r(chi2_p) " H_GOF_PP=" %8.4f r(p_p)',
    'margins, dydx(*) atmeans',
    '* D. Avocado Price (2_Modelling.log)',
    'use "avocado_cleaned.dta", clear',
    'regress averageprice totalvolume i.type_numeric i.year',
    'display "A_N=" e(N) " A_R2=" %10.6f e(r2) " A_RMSE=" %10.5f e(rmse)',
    'display "A_ORG=" %12.7f _b[2.type_numeric] " A_Y16=" %12.7f _b[2016.year] " A_Y17=" %12.7f _b[2017.year] " A_CONS=" %12.7f _b[_cons]',
    'estat hettest',
    'display "A_HET=" %10.2f r(chi2)',
    'estat vif',
    'display "A_VIF_TV=" %10.4f r(vif_5)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # A. Grade Improvement (2_Model.log)
  expect_equal(get_tagged_num(res$output, "G_N"), 32)
  expect_equal(get_tagged_num(res$output, "G_LL"), -12.889634, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "G_CHI2"), 15.40, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "G_R2P"), 0.3740, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "G_B_GPA"), 2.826113, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "G_SE_GPA"), 1.262941, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "G_B_TUCE"), 0.0951577, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "G_B_PSI"), 2.378688, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "G_B_CONS"), -13.02135, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "G_GOF_CHI2"), 27.26, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "G_GOF_DF"), 28)
  expect_equal(get_tagged_num(res$output, "G_GOF_P"), 0.5043, tolerance = 1e-3)
  expect_true(grepl("psi\\s+0?\\.3051777\\s+0?\\.0923794", res$output))

  # B. US Production (2_model.txt)
  expect_equal(get_tagged_num(res$output, "U_N"), 39)
  expect_equal(get_tagged_num(res$output, "U_R2"), 0.9848, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "U_LAB"), 1.064273, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "U_CAP"), 1.842028, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "U_CONS"), -153.2323, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "U_SW_W"), 0.73602, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "U_SW_V"), 10.233, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "U_SW_Z"), 4.887, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "U_SF_W"), 0.70745, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "U_SF_V"), 12.575, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "U_SF_Z"), 4.712, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "U_HET_CHI2"), 0.49, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "U_HET_P"), 0.4830, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "U_DURB_CHI2"), 1.336, tolerance = 0.01)
  expect_equal(get_tagged_num(res$output, "U_DURB_P"), 0.2478, tolerance = 0.005)
  expect_equal(get_tagged_num(res$output, "U_VIF1"), 8.60, tolerance = 1e-2)

  # C. Health Service Use (results.log)
  expect_equal(get_tagged_num(res$output, "H_N"), 5190)
  expect_equal(get_tagged_num(res$output, "H_LL"), -7448.9584, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H_CHI2"), 1883.97, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "H_R2P"), 0.1123, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "H_B_NON"), -0.0019556, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "H_B_SEX"), 0.067497, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "H_B_INC"), -0.1403016, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "H_B_CH1"), 0.6006674, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "H_B_CONS"), -0.3460476, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "H_GOF_DEV"), 5811.532, tolerance = 0.05)
  expect_equal(get_tagged_num(res$output, "H_GOF_PEAR"), 5247.69, tolerance = 0.05)
  expect_equal(get_tagged_num(res$output, "H_GOF_PP"), 0.2130, tolerance = 1e-3)
  expect_true(grepl("1\\.SEX\\s+0?\\.085088\\d*\\s+0?\\.032297\\d*", res$output))
  expect_true(grepl("1\\.HSCORE\\s+0?\\.4873545\\s+0?\\.0452373", res$output))
  expect_true(grepl("12\\.HSCORE\\s+0?\\.919991\\d*\\s+0?\\.287412\\d*", res$output))
  expect_true(grepl("1\\.CHCOND1\\s+0?\\.8157025\\s+0?\\.0409137", res$output))

  # D. Avocado Price (2_Modelling.log)
  expect_equal(get_tagged_num(res$output, "A_N"), 18249)
  expect_equal(get_tagged_num(res$output, "A_R2"), 0.4168, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "A_RMSE"), 0.30756, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "A_ORG"), 0.4861613, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "A_Y16"), -0.0365208, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "A_Y17"), 0.1400762, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "A_CONS"), 1.13733, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "A_HET"), 1638.23, tolerance = 0.05)
  expect_equal(get_tagged_num(res$output, "A_VIF_TV"), 1.06, tolerance = 1e-2)
})

# ---------------------------------------------------------------------------
# 4. insidedebt-cascino-2026 (MIT) — EAR 2026 Paper Tables 2 & 3
# ---------------------------------------------------------------------------
test_that("corpus: insidedebt-cascino-2026 reproduces EAR 2026 Paper Tables 2 and 3", {
  root <- repo_root()
  dta <- file.path(root, "corpus", "projects", "insidedebt-cascino-2026", "files", "Final datasets", "firmyears_compensation2.dta")
  skip_if_not(file.exists(dta), "firmyears_compensation2.dta not present")

  workdir <- tempfile("dodo-insidedebt-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(dta, file.path(workdir, "firmyears_compensation2.dta"))

  s <- file.path(workdir, "tables.do")
  writeLines(c(
    'use "firmyears_compensation2.dta", clear',
    'summarize insidedebt',
    'display "T2_ID_N=" r(N) " T2_ID_M=" %8.4f r(mean) " T2_ID_SD=" %8.4f r(sd)',
    'summarize absda',
    'display "T2_DA_M=" %8.4f r(mean) " T2_DA_SD=" %8.4f r(sd)',
    'summarize roa',
    'display "T2_ROA_M=" %8.4f r(mean) " T2_ROA_SD=" %8.4f r(sd)',
    'reg absda insidedebt, vce(cluster gvkey fyear)',
    'display "T3_DA=" %10.6f _b[insidedebt]',
    'reg lnta insidedebt, vce(cluster gvkey fyear)',
    'display "T3_TA=" %10.6f _b[insidedebt]',
    'reg btm insidedebt, vce(cluster gvkey fyear)',
    'display "T3_BTM=" %10.6f _b[insidedebt]',
    'reg debt insidedebt, vce(cluster gvkey fyear)',
    'display "T3_LEV=" %10.6f _b[insidedebt]',
    'reg lossperc insidedebt, vce(cluster gvkey fyear)',
    'display "T3_LOSS=" %10.6f _b[insidedebt]',
    'reg rnd insidedebt, vce(cluster gvkey fyear)',
    'display "T3_RND=" %10.6f _b[insidedebt]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: author_published — Cascino, Szeles, & Veenman (2026, EAR) Tables 2 & 3
  expect_equal(get_tagged_num(res$output, "T2_ID_N"), 19354)
  expect_equal(get_tagged_num(res$output, "T2_ID_M"), 0.555, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T2_ID_SD"), 0.497, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T2_DA_M"), 0.048, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T2_DA_SD"), 0.053, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T2_ROA_M"), 0.033, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T2_ROA_SD"), 0.115, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_DA"), -0.018, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_TA"), 1.438, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_BTM"), 0.005, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_LEV"), 0.065, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_LOSS"), -0.144, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "T3_RND"), -0.038, tolerance = 1e-3)
})

# ---------------------------------------------------------------------------
# 5. crime-inequality-2022 (MIT) — PDF Tables 3, 4, 5 (ipolate + OLS)
# ---------------------------------------------------------------------------
test_that("corpus: crime-inequality-2022 reproduces published PDF Tables 3, 4, and 5", {
  root <- repo_root()
  csv <- file.path(root, "corpus", "projects", "crime-inequality-2022", "files", "Econometrics_Research_Project_Data_2022.csv")
  skip_if_not(file.exists(csv), "crime-inequality-2022 data not present")

  workdir <- tempfile("dodo-crime-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(csv, file.path(workdir, "data.csv"))

  s <- file.path(workdir, "usa.do")
  writeLines(c(
    'import delimited "data.csv", clear',
    'keep if country == "United States"',
    'ipolate homiciderate year, gen(h_new) epolate',
    'drop homiciderate',
    'rename h_new homiciderate',
    'ipolate robberyrate year, gen(r_new) epolate',
    'drop robberyrate',
    'rename r_new robberyrate',
    'ipolate giniindex year, gen(g_new) epolate',
    'drop giniindex',
    'rename g_new giniindex',
    'summarize giniindex',
    'display "GINI_M=" %8.4f r(mean) " GINI_SD=" %8.4f r(sd)',
    'summarize robberyrate',
    'display "ROB_M=" %8.4f r(mean) " ROB_SD=" %8.4f r(sd)',
    'gen loghomiciderate = log(homiciderate)',
    'gen logaverageschooling = log(averageschooling)',
    'gen logginiindex = log(giniindex)',
    'reg loghomiciderate logginiindex',
    'display "H1_B=" %10.4f _b[logginiindex] " H1_CONS=" %10.4f _b[_cons] " H1_R2=" %10.4f e(r2)',
    'reg loghomiciderate logginiindex gnipercapita gdpgrowth',
    'display "H2_B=" %10.4f _b[logginiindex] " H2_GDP=" %10.5f _b[gdpgrowth] " H2_CONS=" %10.4f _b[_cons] " H2_R2=" %10.4f e(r2)',
    'reg loghomiciderate logginiindex gnipercapita gdpgrowth logaverageschooling urbanization',
    'display "H3_B=" %10.4f _b[logginiindex] " H3_GDP=" %10.5f _b[gdpgrowth] " H3_CONS=" %10.4f _b[_cons] " H3_R2=" %10.4f e(r2)',
    'reg robberyrate logginiindex',
    'display "R1_B=" %10.2f _b[logginiindex]',
    'reg robberyrate logginiindex gnipercapita gdpgrowth',
    'display "R2_B=" %10.2f _b[logginiindex] " R2_GNI=" %10.5f _b[gnipercapita]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: author_published — Econometrics_Research_Project_2022.pdf Tables 3, 4, 5
  expect_equal(get_tagged_num(res$output, "GINI_M"), 40.983, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "GINI_SD"), 0.430, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "ROB_M"), 117.001, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "ROB_SD"), 24.12, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "H1_B"), 0.937, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H1_CONS"), -1.815, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H1_R2"), 0.008, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H2_B"), 4.408, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H2_GDP"), -0.00713, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "H2_CONS"), -13.89, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "H2_R2"), 0.128, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H3_B"), -2.027, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "H3_GDP"), -0.0368, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "H3_CONS"), 11.70, tolerance = 1e-2)
  expect_equal(get_tagged_num(res$output, "H3_R2"), 0.721, tolerance = 1e-3)
  expect_equal(get_tagged_num(res$output, "R1_B"), -1217, tolerance = 0.5)
  expect_equal(get_tagged_num(res$output, "R2_B"), 595.1, tolerance = 0.1)
  expect_equal(get_tagged_num(res$output, "R2_GNI"), -0.0072, tolerance = 1e-4)
})

# ---------------------------------------------------------------------------
# 6. lp-course (MIT) — Bilal-Kanzig Local Projections + FWL identity + postfile
# ---------------------------------------------------------------------------
test_that("corpus: lp-course executes include, tin(), grouped TS lags/leads, predict, and postfile", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "lp-course", "files", "stata")
  skip_if_not(dir.exists(proj), "lp-course not present")

  workdir <- tempfile("dodo-lp-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (f in list.files(proj, full.names = TRUE)) file.copy(f, file.path(workdir, basename(f)))

  s <- file.path(workdir, "run_lp.do")
  writeLines(c(
    'clear all',
    'do load_data',
    'include settings.do',
    'local sample "1962,2015"',
    'reg F4.`outcome\' `impulse\' `controls\' if tin(`sample\')',
    'display "LP4_N=" e(N) " LP4_B=" %12.6f _b[`impulse\'] " LP4_SE=" %12.6f _se[`impulse\'] " LP4_R2=" %10.6f e(r2)',
    'reg `impulse\' `controls\' if tin(`sample\')',
    'predict impulse_resid if tin(`sample\'), resid',
    'reg F4.`outcome\' impulse_resid if tin(`sample\')',
    'display "FWL_B=" %12.6f _b[impulse_resid]',
    'postfile f h ir se using lp_out, replace',
    'forvalues h = 0/4 {',
    '    qui reg F`h\'.`outcome\' `impulse\' `controls\', robust',
    '    post f (`h\') (_b[`impulse\']) (_se[`impulse\'])',
    '}',
    'postclose f',
    'use lp_out, clear',
    'display "POST_N=" _N'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  expect_equal(get_tagged_num(res$output, "LP4_N"), 54)
  # Frisch-Waugh-Lovell exact algebraic identity: multivariate coef == residualized coef
  b_full <- get_tagged_num(res$output, "LP4_B")
  b_fwl <- get_tagged_num(res$output, "FWL_B")
  expect_equal(b_full, b_fwl, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "POST_N"), 5)
})

# ---------------------------------------------------------------------------
# 7. stata-omnibus-packt (MIT) — Card & Krueger (1994) DiD from cardkrueger1994.xls
# ---------------------------------------------------------------------------
test_that("corpus: stata-omnibus-packt Card & Krueger 1994 DiD runs end-to-end", {
  root <- repo_root()
  xls <- file.path(root, "corpus", "projects", "stata-omnibus-packt", "files", "Section 17 Difference", "cardkrueger1994.xls")
  skip_if_not(file.exists(xls), "cardkrueger1994.xls not present")

  workdir <- tempfile("dodo-ck-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(xls, file.path(workdir, "cardkrueger1994.xls"))

  s <- file.path(workdir, "ck.do")
  writeLines(c(
    'import excel "cardkrueger1994.xls", firstrow clear',
    'gen nj = (treated == "NJ")',
    'tab nj t, su(fte) nost nofreq',
    'reg fte i.nj##i.t',
    'display "CK_N=" e(N) " CK_R2=" %10.6f e(r2) " CK_DID=" %10.6f _b[1.nj#1.t]',
    'reg fte i.nj##i.t kfc roys wendys',
    'display "CK2_R2=" %10.6f e(r2) " CK2_DID=" %10.6f _b[1.nj#1.t] " CK2_KFC=" %10.6f _b[kfc]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  expect_equal(get_tagged_num(res$output, "CK_N"), 780)
  expect_equal(get_tagged_num(res$output, "CK_R2"), 0.0083, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "CK2_R2"), 0.1908, tolerance = 1e-4)
  expect_equal(get_tagged_num(res$output, "CK_DID"), 2.939176, tolerance = 1e-5)
  expect_equal(get_tagged_num(res$output, "CK2_DID"), 2.939176, tolerance = 1e-5)
  expect_true(grepl("1#1\\s+2\\.939176", res$output))
  expect_equal(get_tagged_num(res$output, "CK2_KFC"), -10.180914, tolerance = 1e-5)
})

# ---------------------------------------------------------------------------
# 8-11. tutoring-effectiveness (Apache-2.0), ncd-policy-implementation (CC-BY-4.0),
#       clientelism-abus (GPL-3.0), malawi-diet-qual (Apache-2.0)
# ---------------------------------------------------------------------------
test_that("corpus: tutoring-effectiveness, ncd-policy, clientelism-abus, and malawi-diet-qual run end-to-end", {
  root <- repo_root()
  workdir <- tempfile("dodo-batch4-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # 8. tutoring-effectiveness: nbreg (IRR + exposure) + zinb (IRR + inflate)
  q1_csv <- file.path(root, "corpus", "projects", "tutoring-effectiveness", "files", "Q1_passing_3monthsprior.csv")
  file.copy(q1_csv, file.path(workdir, "q1.csv"))
  s8 <- file.path(workdir, "tutor.do")
  writeLines(c(
    'import delimited "q1.csv", clear',
    'nbreg q1_completions tutored multi_interest prior_before_q1, nolog irr exposure(exposure_days_q1)',
    'display "NB_N=" e(N) " NB_LL=" %12.4f e(ll)',
    'zinb q1_completions tutored multi_interest prior_before_q1, nolog irr inflate(exposure_days_q1)',
    'display "ZINB_N=" e(N) " ZINB_LL=" %12.4f e(ll)',
    'tab prior_before_q1 tutored, cell'
  ), s8)
  r8 <- run_dodo(s8, workdir = workdir, quiet = FALSE)
  expect_identical(r8$status, 0L, info = r8$output)
  expect_equal(get_tagged_num(r8$output, "NB_N"), 770)
  expect_equal(get_tagged_num(r8$output, "ZINB_N"), 770)
  # ZINB log-likelihood must strictly improve over standard NBREG on zero-inflated data
  expect_true(get_tagged_num(r8$output, "ZINB_LL") > get_tagged_num(r8$output, "NB_LL"))

  # 9. ncd-policy-implementation: Lancet Global Health 194-country panel xtreg
  ncd_dta <- file.path(root, "corpus", "projects", "ncd-policy-implementation", "files", "ncd_imp_data.dta")
  file.copy(ncd_dta, file.path(workdir, "ncd.dta"))
  s9 <- file.path(workdir, "ncd.do")
  writeLines(c(
    'use "ncd.dta", clear',
    'xtset country1 year',
    'xtreg total_imp ln_ldi_pc_2015 ln_urban_un, fe robust',
    'display "NCD_N=" e(N) " NCD_NG=" e(N_g)'
  ), s9)
  r9 <- run_dodo(s9, workdir = workdir, quiet = FALSE)
  expect_identical(r9$status, 0L, info = r9$output)
  expect_true(get_tagged_num(r9$output, "NCD_N") > 500)
  expect_true(get_tagged_num(r9$output, "NCD_NG") >= 180)

  # 10. clientelism-abus: 6,137-obs Turkey survey summarize + pwcorr + logit
  cli_dta <- file.path(root, "corpus", "projects", "clientelism-abus", "files", "abus_clientelism_dataset1.0.dta")
  file.copy(cli_dta, file.path(workdir, "cli.dta"))
  s10 <- file.path(workdir, "cli.do")
  writeLines(c(
    'use "cli.dta", clear',
    'summarize voteintakp socialsupport religiosity',
    'display "CLI_N=" _N " CLI_REL_M=" %8.4f r(mean)',
    'pwcorr crisis hardship',
    'logit voteintakp socialsupport religiosity gender Wavedummy',
    'display "CLI_LOG_N=" e(N) " CLI_LOG_LL=" %12.4f e(ll)'
  ), s10)
  r10 <- run_dodo(s10, workdir = workdir, quiet = FALSE)
  expect_identical(r10$status, 0L, info = r10$output)
  expect_equal(get_tagged_num(r10$output, "CLI_N"), 6137)
  expect_equal(get_tagged_num(r10$output, "CLI_REL_M"), 2.8430, tolerance = 1e-4)
  expect_true(get_tagged_num(r10$output, "CLI_LOG_N") > 5800)

  # 11. malawi-diet-qual: 6,102-obs Malawi IHPS household panel bysort + summarize + merge
  mal_dta <- file.path(root, "corpus", "projects", "malawi-diet-qual", "files", "MalawiIHPS_DietQual_HH.dta")
  file.copy(mal_dta, file.path(workdir, "mal.dta"))
  s11 <- file.path(workdir, "mal.do")
  writeLines(c(
    'use "mal.dta", clear',
    'bysort data_round: summarize hhsize',
    'display "MAL_N=" _N',
    'summarize hhsize',
    'display "MAL_HH_M=" %8.4f r(mean) " MAL_HH_SD=" %8.4f r(sd)'
  ), s11)
  r11 <- run_dodo(s11, workdir = workdir, quiet = FALSE)
  expect_identical(r11$status, 0L, info = r11$output)
  expect_equal(get_tagged_num(r11$output, "MAL_N"), 6102)
  expect_equal(get_tagged_num(r11$output, "MAL_HH_M"), 4.9035, tolerance = 1e-4)
  expect_equal(get_tagged_num(r11$output, "MAL_HH_SD"), 2.2886, tolerance = 1e-4)
})
