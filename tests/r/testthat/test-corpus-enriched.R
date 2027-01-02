test_that("stataguide-accounting ch4_did matches author-published Stata tables in Veenman PDF (pp. 89-90)", {
  root <- repo_root()
  ifrs_dta <- file.path(root, "corpus", "projects", "stataguide-accounting", "files", "Ch4 data", "data_ifrs_liq.dta")
  skip_if_not(file.exists(ifrs_dta), "data_ifrs_liq.dta not present")

  workdir <- tempfile("dodo-stataguide-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(ifrs_dta, file.path(workdir, "data_ifrs_liq.dta"))

  s <- file.path(workdir, "did_and_cluster.do")
  writeLines(c(
    'use "data_ifrs_liq.dta", clear',
    'gen post = 0 if year < 2005',
    'replace post = 1 if year > 2005',
    'tabulate ifrs post, summarize(zeroreturn) means',
    'gen post_ifrs = post * ifrs',
    'reg zeroreturn ifrs post post_ifrs, cluster(countryid)',
    'display "DID_N=" %18.0f e(N)',
    'display "DID_G=" %18.0f e(N_clust)',
    'display "DID_R2=" %18.10f e(r2)',
    'display "DID_RMSE=" %18.10f e(rmse)',
    'display "DID_B_IFRS=" %18.10f _b[ifrs]',
    'display "DID_SE_IFRS=" %18.10f _se[ifrs]',
    'display "DID_B_POST=" %18.10f _b[post]',
    'display "DID_SE_POST=" %18.10f _se[post]',
    'display "DID_B_INT=" %18.10f _b[post_ifrs]',
    'display "DID_SE_INT=" %18.10f _se[post_ifrs]',
    'display "DID_B_CONS=" %18.10f _b[_cons]',
    'display "DID_SE_CONS=" %18.10f _se[_cons]',
    'reg zeroreturn ifrs##post, cluster(countryid)',
    'display "FAC_B_IFRS=" %18.10f _b[1.ifrs]',
    'display "FAC_SE_IFRS=" %18.10f _se[1.ifrs]',
    'display "FAC_B_POST=" %18.10f _b[1.post]',
    'display "FAC_SE_POST=" %18.10f _se[1.post]',
    'display "FAC_B_INT=" %18.10f _b[1.ifrs#1.post]',
    'display "FAC_SE_INT=" %18.10f _se[1.ifrs#1.post]',
    'display "FAC_B_CONS=" %18.10f _b[_cons]',
    'display "FAC_SE_CONS=" %18.10f _se[_cons]',
    'display "INVTT_9=" %18.10f invttail(9, 0.009)',
    'display "INVTT_9999=" %18.10f invttail(9999, 0.009)',
    'display "INVT_500=" %18.10f invt(498, 0.025)'
  ), s)
  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }

  # Provenance: author_published — Stata Guide - David Veenman v5.0 (Sept 2023).pdf, pp. 89-90
  expect_equal(get_val(res$output, "DID_N"), 111301)
  expect_equal(get_val(res$output, "DID_G"), 21)
  expect_equal(get_val(res$output, "DID_R2"), 0.0779, tolerance = 1e-4)
  expect_equal(get_val(res$output, "DID_RMSE"), 0.2327, tolerance = 1e-4)
  expect_equal(get_val(res$output, "DID_B_IFRS"), 0.1945425, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_SE_IFRS"), 0.0436291, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_B_POST"), -0.0159949, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_SE_POST"), 0.0164295, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_B_INT"), -0.0867924, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_SE_INT"), 0.0179522, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_B_CONS"), 0.2323835, tolerance = 1e-6)
  expect_equal(get_val(res$output, "DID_SE_CONS"), 0.0237324, tolerance = 1e-6)

  # Identical numbers via factor interaction syntax `reg zeroreturn ifrs##post, cluster(countryid)`
  expect_equal(get_val(res$output, "FAC_B_IFRS"), 0.1945425, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_SE_IFRS"), 0.0436291, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_B_POST"), -0.0159949, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_SE_POST"), 0.0164295, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_B_INT"), -0.0867924, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_SE_INT"), 0.0179522, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_B_CONS"), 0.2323835, tolerance = 1e-6)
  expect_equal(get_val(res$output, "FAC_SE_CONS"), 0.0237324, tolerance = 1e-6)

  # Exact mathematical quantiles for Student's t distribution
  expect_equal(get_val(res$output, "INVTT_9"), qt(1 - 0.009, df = 9), tolerance = 1e-4)
  expect_equal(get_val(res$output, "INVTT_9999"), qt(1 - 0.009, df = 9999), tolerance = 1e-4)
  expect_equal(get_val(res$output, "INVT_500"), qt(0.025, df = 498), tolerance = 1e-4)

  # Pre-trend DiD interaction on data_ifrs_liq.dta (Veenman PDF p. 94, author_published)
  s_pre <- file.path(workdir, "pretrend.do")
  writeLines(c(
    'use "data_ifrs_liq.dta", clear',
    'summarize year, meanonly',
    'gen time = 1 + year - r(min)',
    'reg zeroreturn i.ifrs##c.time if year < 2005, cluster(countryid)',
    'display "PRE_N=" %18.0f e(N)',
    'display "PRE_R2=" %18.6f e(r2)',
    'display "PRE_RMSE=" %18.6f e(rmse)',
    'display "PRE_B_IFRS=" %18.7f _b[1.ifrs]',
    'display "PRE_SE_IFRS=" %18.7f _se[1.ifrs]',
    'display "PRE_B_TIME=" %18.7f _b[time]',
    'display "PRE_SE_TIME=" %18.7f _se[time]',
    'display "PRE_B_INT=" %18.7f _b[1.ifrs#c.time]',
    'display "PRE_SE_INT=" %18.7f _se[1.ifrs#c.time]',
    'display "PRE_B_CONS=" %18.7f _b[_cons]',
    'display "PRE_SE_CONS=" %18.7f _se[_cons]',
    '* Stata 18/19 multiway clustering (ch4_clustering.do): vce(cluster countryid year)',
    'reg zeroreturn ifrs, vce(cluster countryid year)',
    'display "MW_DFR=" %18.0f e(df_r)',
    'display "MW_SE=" %18.10f _se[ifrs]'
  ), s_pre)
  r_pre <- run_dodo(s_pre, workdir = workdir, quiet = FALSE)
  expect_identical(r_pre$status, 0L, info = r_pre$output)
  expect_equal(get_val(r_pre$output, "PRE_N"), 56263)
  expect_equal(get_val(r_pre$output, "PRE_R2"), 0.1145, tolerance = 1e-4)
  expect_equal(get_val(r_pre$output, "PRE_RMSE"), 0.23115, tolerance = 1e-4)
  expect_equal(get_val(r_pre$output, "PRE_B_IFRS"), 0.1370058, tolerance = 1e-6)
  expect_equal(get_val(r_pre$output, "PRE_SE_IFRS"), 0.052788, tolerance = 1e-5)
  expect_equal(get_val(r_pre$output, "PRE_B_TIME"), -0.0083804, tolerance = 1e-6)
  expect_equal(get_val(r_pre$output, "PRE_SE_TIME"), 0.0067808, tolerance = 1e-6)
  expect_equal(get_val(r_pre$output, "PRE_B_INT"), 0.0118943, tolerance = 1e-6)
  expect_equal(get_val(r_pre$output, "PRE_SE_INT"), 0.0069317, tolerance = 1e-6)
  expect_equal(get_val(r_pre$output, "PRE_B_CONS"), 0.273432, tolerance = 1e-5)
  expect_equal(get_val(r_pre$output, "PRE_SE_CONS"), 0.0327904, tolerance = 1e-6)
  # 21 countries, 16 years -> min(G_1, G_2) - 1 = 15
  expect_equal(get_val(r_pre$output, "MW_DFR"), 15)
  expect_true(get_val(r_pre$output, "MW_SE") > 0)
})

test_that("stataguide-accounting 50-variable collinear logit on lvdata.dta matches Veenman PDF (p. 104)", {
  root <- repo_root()
  lv_dta <- file.path(root, "corpus", "projects", "stataguide-accounting", "files", "Ch4 data", "lvdata.dta")
  skip_if_not(file.exists(lv_dta), "lvdata.dta not present")

  workdir <- tempfile("dodo-lvlogit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(lv_dta, file.path(workdir, "lvdata.dta"))

  s <- file.path(workdir, "lv_logit.do")
  writeLines(c(
    'use "lvdata.dta", clear',
    'logit treatment timedum_* lnta btm lnage salesgr lnsdearn spdum rnd div cfo acc expsc inta depr ng_indus',
    'display "LV_N=" %18.0f e(N)',
    'display "LV_DFM=" %18.0f e(df_m)',
    'display "LV_LL=" %18.6f e(ll)',
    'display "LV_CHI2=" %18.6f e(chi2)',
    'display "LV_R2P=" %18.6f e(r2_p)',
    'display "LV_TD1=" %18.6f _b[timedum_1]',
    'display "LV_TD36=" %18.6f _b[timedum_36]',
    'display "LV_B_LNTA=" %18.6f _b[lnta]',
    'display "LV_SE_LNTA=" %18.6f _se[lnta]',
    'display "LV_B_CFO=" %18.6f _b[cfo]',
    'display "LV_SE_CFO=" %18.6f _se[cfo]',
    'display "LV_B_EXPSC=" %18.6f _b[expsc]',
    'display "LV_SE_EXPSC=" %18.6f _se[expsc]',
    'display "LV_B_NG=" %18.6f _b[ng_indus]',
    'display "LV_SE_NG=" %18.6f _se[ng_indus]',
    'display "LV_B_CONS=" %18.6f _b[_cons]',
    'display "LV_SE_CONS=" %18.6f _se[_cons]'
  ), s)
  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }

  # Provenance: author_published — Stata Guide - David Veenman v5.0 (Sept 2023).pdf, p. 104
  expect_equal(get_val(res$output, "LV_N"), 9259)
  expect_equal(get_val(res$output, "LV_DFM"), 49)
  expect_equal(get_val(res$output, "LV_LL"), -2734.4838, tolerance = 1e-3)
  expect_equal(get_val(res$output, "LV_CHI2"), 3697.36, tolerance = 0.02)
  expect_equal(get_val(res$output, "LV_R2P"), 0.4034, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_TD1"), 1.273881, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_TD36"), 0.0, tolerance = 1e-12)
  expect_equal(get_val(res$output, "LV_B_LNTA"), 0.5459653, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_SE_LNTA"), 0.0291749, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_B_CFO"), 20.68008, tolerance = 1e-3)
  expect_equal(get_val(res$output, "LV_SE_CFO"), 1.212625, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_B_EXPSC"), 80.25899, tolerance = 1e-3)
  expect_equal(get_val(res$output, "LV_SE_EXPSC"), 6.616544, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_B_NG"), 7.235906, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_SE_NG"), 0.2597329, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_B_CONS"), -9.171973, tolerance = 1e-4)
  expect_equal(get_val(res$output, "LV_SE_CONS"), 0.4257103, tolerance = 1e-4)
})

test_that("stata-course-5week all 26 non-lifeexp scripts run unmodified and import excel matches CSV/DTA ground truth", {
  root <- repo_root()
  sc_root <- file.path(root, "corpus", "projects", "stata-course-5week", "files")
  auto_dta <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  auto_xlsx <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.xlsx")
  da_xlsx1 <- file.path(root, "corpus", "projects", "da-coding-stata", "files", "lec02_open_save", "managers_epl.xlsx")
  da_xlsx2 <- file.path(root, "corpus", "projects", "da-coding-stata", "files", "lec08_moredatasets", "lec08_hw_data1.xlsx")
  skip_if_not(file.exists(auto_dta) && file.exists(auto_xlsx) && dir.exists(sc_root), "course/excel files not present")

  # 1. Verify import excel on auto.xlsx matches auto.dta (exact row count, columns, and numeric values)
  tmp_xl <- tempfile("dodo-excel-")
  dir.create(tmp_xl, recursive = TRUE)
  on.exit(unlink(tmp_xl, recursive = TRUE), add = TRUE)
  file.copy(auto_xlsx, file.path(tmp_xl, "auto.xlsx"))
  file.copy(file.path(sc_root, "data", "ex1.xlsx"), file.path(tmp_xl, "ex1.xlsx"))
  file.copy(da_xlsx1, file.path(tmp_xl, "managers_epl.xlsx"))
  file.copy(da_xlsx2, file.path(tmp_xl, "lec08_hw_data1.xlsx"))

  xl_do <- file.path(tmp_xl, "test_excel.do")
  writeLines(c(
    'import excel "auto.xlsx", firstrow clear',
    'save "auto_from_xl.dta", replace',
    'import excel "ex1.xlsx", firstrow clear',
    'save "ex1_from_xl.dta", replace',
    'import excel "managers_epl.xlsx", firstrow clear',
    'assert _N > 0',
    'import excel "lec08_hw_data1.xlsx", firstrow clear',
    'assert _N > 0'
  ), xl_do)
  r_xl <- run_dodo(xl_do, workdir = tmp_xl, quiet = TRUE)
  expect_identical(r_xl$status, 0L, info = r_xl$output)

  auto_ref <- haven::read_dta(auto_dta)
  auto_xl <- haven::read_dta(file.path(tmp_xl, "auto_from_xl.dta"))
  expect_identical(nrow(auto_xl), nrow(auto_ref))
  expect_equal(as.numeric(auto_xl$price), as.numeric(auto_ref$price))
  expect_equal(as.numeric(auto_xl$mpg), as.numeric(auto_ref$mpg))
  expect_equal(as.numeric(auto_xl$weight), as.numeric(auto_ref$weight))

  ex1_csv <- suppressWarnings(read.csv(file.path(sc_root, "data", "ex1.csv")))
  ex1_xl <- haven::read_dta(file.path(tmp_xl, "ex1_from_xl.dta"))
  expect_identical(nrow(ex1_xl), nrow(ex1_csv))
  expect_equal(as.numeric(ex1_xl$a), as.numeric(ex1_csv$a))
  expect_equal(as.character(ex1_xl$message), as.character(ex1_csv$message))

  # 2. Run all 26 non-lifeexp scripts from stata-course-5week unmodified
  tmp_sc <- tempfile("dodo-sc5w-")
  dir.create(tmp_sc, recursive = TRUE)
  on.exit(unlink(tmp_sc, recursive = TRUE), add = TRUE)
  file.copy(list.files(sc_root, full.names = TRUE), tmp_sc, recursive = TRUE)
  for (w in paste0("week", 1:5)) {
    file.copy(auto_dta, file.path(tmp_sc, w, "auto.dta"))
  }
  lifeexp_scripts <- c(
    "week1/session1_lecture.do",
    "week1/session2_answers.do",
    "week1/session2_homework.do",
    "week2/session3_answers.do"
  )
  all_dos <- sort(list.files(tmp_sc, pattern = "\\.do$", recursive = TRUE))
  runnable_dos <- setdiff(all_dos, lifeexp_scripts)
  expect_identical(length(runnable_dos), 26L)
  for (rel in runnable_dos) {
    full_path <- file.path(tmp_sc, rel)
    res <- run_dodo(full_path, workdir = dirname(full_path), quiet = TRUE, extra_args = c("--allow-gui-noop"))
    expect_identical(res$status, 0L, info = paste(rel, "\n", res$output))
  }
})

test_that("jpal-sample-size-power J-PAL_Power_built_in_commands.do runs 100% unmodified", {
  root <- repo_root()
  jpal_dir <- file.path(root, "corpus", "projects", "jpal-sample-size-power", "files")
  script <- file.path(jpal_dir, "J-PAL_Power_built_in_commands.do")
  skip_if_not(file.exists(script), "J-PAL_Power_built_in_commands.do not present")

  tmp <- tempfile("dodo-jpal-builtin-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file.copy(list.files(jpal_dir, full.names = TRUE), tmp, recursive = TRUE)

  res <- run_dodo(file.path(tmp, "J-PAL_Power_built_in_commands.do"), workdir = tmp, quiet = FALSE, ignore_cd = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl("minimum sample size needed is 352", res$output, fixed = TRUE))
  expect_true(grepl("minimum sample size needed is 350", res$output, fixed = TRUE))
  expect_true(grepl("minimum sample size of 548", res$output, fixed = TRUE))
  expect_true(grepl("Intraclass", res$output, fixed = TRUE))
  expect_true(grepl("0\\.13560\\s+0\\.01470", res$output))
  # Stata's `power twomeans, cluster` uses a z-test:
  # ceil(2 * (z_{0.975} + z_{0.8})^2 * (1 + 49 * 0.13560) / (0.3^2 * 50)) = 27
  # (the legacy summary.rs t-approximation previously returned 28).
  expect_true(grepl("minimum of 27 control clusters and 27 treatment clusters", res$output, fixed = TRUE))
})

test_that("qreg and margins (dydx & predictive margins) match exact analytical definitions on auto.dta", {
  root <- repo_root()
  auto_dta <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(file.exists(auto_dta), "auto.dta not present")

  tmp <- tempfile("dodo-qreg-margins-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file.copy(auto_dta, file.path(tmp, "auto.dta"))

  s <- file.path(tmp, "test_qm.do")
  writeLines(c(
    'use "auto.dta", clear',
    'qreg price mpg weight',
    'display "QREG_N=" %18.0f e(N)',
    'display "QREG_B_WT=" %18.6f _b[weight]',
    'regress price weight foreign##c.mpg',
    'margins, dydx(weight mpg foreign)',
    'matrix b_ame = r(b)',
    'matrix V_ame = r(V)',
    'display "AME_WT=" %18.10f b_ame[1, 1]',
    'display "AME_MPG=" %18.10f b_ame[1, 2]',
    'display "AME_FOR=" %18.10f b_ame[1, 3]',
    'display "AME_SE_WT=" %18.10f sqrt(V_ame[1, 1])',
    'margins foreign',
    'matrix b_pm = r(b)',
    'display "PM_0=" %18.10f b_pm[1, 1]',
    'display "PM_1=" %18.10f b_pm[1, 2]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  expect_equal(get_val(res$output, "QREG_N"), 74)
  # Median slope on weight (~0.578) is well below OLS slope (~1.747) due to luxury-car outliers
  expect_true(get_val(res$output, "QREG_B_WT") > 0.3 && get_val(res$output, "QREG_B_WT") < 1.0)

  # Exact closed-form AMEs and predictive margins for linear interaction model price ~ weight + foreign*mpg
  df <- as.data.frame(haven::read_dta(auto_dta))
  df$foreign <- as.numeric(df$foreign)
  fit <- lm(price ~ weight + foreign * mpg, data = df)
  b <- coef(fit)
  ame_wt <- unname(b["weight"])
  ame_mpg <- unname(b["mpg"] + mean(df$foreign) * b["foreign:mpg"])
  ame_for <- unname(b["foreign"] + mean(df$mpg) * b["foreign:mpg"])
  df0 <- df; df0$foreign <- 0
  df1 <- df; df1$foreign <- 1
  pm0 <- mean(predict(fit, newdata = df0))
  pm1 <- mean(predict(fit, newdata = df1))

  expect_equal(get_val(res$output, "AME_WT"), ame_wt, tolerance = 1e-5)
  expect_equal(get_val(res$output, "AME_MPG"), ame_mpg, tolerance = 1e-5)
  expect_equal(get_val(res$output, "AME_FOR"), ame_for, tolerance = 1e-5)
  expect_equal(get_val(res$output, "AME_SE_WT"), unname(summary(fit)$coefficients["weight", "Std. Error"]), tolerance = 1e-4)
  expect_equal(get_val(res$output, "PM_0"), pm0, tolerance = 1e-5)
  expect_equal(get_val(res$output, "PM_1"), pm1, tolerance = 1e-5)
})

test_that("jpal-sample-size-power drawnorm + invt + postfile simulation and baroda data match analytical/R oracles", {
  root <- repo_root()
  baroda_dta <- file.path(root, "corpus", "projects", "jpal-sample-size-power", "files", "baroda_0102_1obs.dta")
  skip_if_not(file.exists(baroda_dta), "baroda_0102_1obs.dta not present")

  workdir <- tempfile("dodo-jpal-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(baroda_dta, file.path(workdir, "baroda_0102_1obs.dta"))

  # Mirrors J-PAL_Power_by_simulation_no_clusters.do with 100 sims for speed
  s <- file.path(workdir, "power_sim.do")
  writeLines(c(
    'tempname sim_name',
    'tempfile sim_results',
    'postfile `sim_name\' reject_t using `sim_results\'',
    'clear',
    'set seed 123456',
    'local sample_size = 500',
    'local effect = 0.2',
    'local prop = 0.5',
    'local alpha = 0.05',
    'local sims = 100',
    'local it = 1',
    'while `it\' <= `sims\' {',
    '    clear',
    '    quietly set obs `sample_size\'',
    '    quietly gen treat = runiform() < `prop\'',
    '    drawnorm error, m(0) sd(1)',
    '    quietly gen outcome = 10 + error',
    '    quietly replace outcome = outcome + `effect\' if treat',
    '    quietly regress outcome treat',
    '    local t_value = _b[treat] / _se[treat]',
    '    local df = `sample_size\' - 2',
    '    local critical_l = invt(`df\', `alpha\' / 2)',
    '    local critical_u = invt(`df\', 1 - `alpha\' / 2)',
    '    local reject_t = (`t_value\' > `critical_u\') | (`t_value\' < `critical_l\')',
    '    post `sim_name\' (`reject_t\')',
    '    local it = `it\' + 1',
    '}',
    'postclose `sim_name\'',
    'use `sim_results\', clear',
    'summarize reject_t, meanonly',
    'display "SIM_POWER=" %18.6f r(mean)',
    'use "baroda_0102_1obs.dta", clear',
    'summarize schoolid, meanonly',
    'display "BARODA_N=" %18.0f r(N)',
    'display "BARODA_MEAN_SCH=" %18.10f r(mean)'
  ), s)
  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  # Theoretical power for n=500, p=0.5, d=0.2, sd=1, alpha=0.05 is ~0.608
  sim_pow <- get_val(res$output, "SIM_POWER")
  expect_true(sim_pow >= 0.45 && sim_pow <= 0.78, info = paste("sim_pow =", sim_pow))

  baroda <- haven::read_dta(baroda_dta)
  expect_equal(get_val(res$output, "BARODA_N"), sum(!is.na(baroda$schoolid)))
  expect_equal(get_val(res$output, "BARODA_MEAN_SCH"), mean(baroda$schoolid, na.rm = TRUE), tolerance = 1e-6)
})

test_that("johansson-2023-jhe 2_2_estmainmodel.do runs unmodified on sim_data.dta and matches R lm()", {
  root <- repo_root()
  sim_dir <- file.path(root, "corpus", "projects", "johansson-2023-jhe", "files", "_simulation")
  sim_dta <- file.path(sim_dir, "sim_data.dta")
  sim_do <- file.path(sim_dir, "2_2_estmainmodel.do")
  skip_if_not(file.exists(sim_dta) && file.exists(sim_do), "johansson-2023-jhe simulation files not present")

  workdir <- tempfile("dodo-jhe-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(sim_dta, file.path(workdir, "sim_data.dta"))
  file.copy(sim_do, file.path(workdir, "2_2_estmainmodel.do"))

  runner <- file.path(workdir, "run_jhe.do")
  writeLines(c(
    'do "2_2_estmainmodel.do"',
    'display "JHE_N=" %18.0f e(N)',
    'display "JHE_B_POST=" %18.10f _b[PostBd]',
    'display "JHE_SE_POST=" %18.10f _se[PostBd]',
    'display "JHE_B_X=" %18.10f _b[x]',
    'display "JHE_R2=" %18.10f e(r2)'
  ), runner)
  res <- run_dodo(runner, workdir = workdir, quiet = FALSE, ignore_cd = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  df <- as.data.frame(haven::read_dta(sim_dta))
  df$age_m <- df$age + 90
  df$age_n <- df$age - 90
  df$PostBd <- as.numeric(df$age >= 0)
  df$agePostBd <- df$age * df$PostBd
  df$period1 <- as.numeric(df$age_m < 0)
  df$period4 <- as.numeric(df$age_n > 0)
  df$period1age <- df$period1 * df$age_m
  df$period4age <- df$period4 * df$age_n
  fit <- lm(y ~ PostBd + age + agePostBd + period1age + period4age + x + time, data = df)

  expect_equal(get_val(res$output, "JHE_N"), nobs(fit))
  expect_equal(get_val(res$output, "JHE_B_POST"), unname(coef(fit)["PostBd"]), tolerance = 1e-6)
  expect_equal(get_val(res$output, "JHE_SE_POST"), unname(summary(fit)$coefficients["PostBd", "Std. Error"]), tolerance = 1e-6)
  expect_equal(get_val(res$output, "JHE_B_X"), unname(coef(fit)["x"]), tolerance = 1e-6)
  expect_equal(get_val(res$output, "JHE_R2"), summary(fit)$r.squared, tolerance = 1e-6)
})

test_that("da-coding-stata lec03HW and lec08 merge datasets match independent R oracles", {
  root <- repo_root()
  da <- file.path(root, "corpus", "projects", "da-coding-stata", "files")
  hw3 <- file.path(da, "lec03_preparation", "lec03HW.dta")
  d3 <- file.path(da, "lec08_moredatasets", "lec08_hw_data3.dta")
  d4 <- file.path(da, "lec08_moredatasets", "lec08_hw_data4.dta")
  skip_if_not(file.exists(hw3) && file.exists(d3) && file.exists(d4), "da-coding-stata files not present")

  workdir <- tempfile("dodo-da-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(hw3, file.path(workdir, "lec03HW.dta"))
  file.copy(d3, file.path(workdir, "lec08_hw_data3.dta"))
  file.copy(d4, file.path(workdir, "lec08_hw_data4.dta"))

  s <- file.path(workdir, "run_da.do")
  writeLines(c(
    'use "lec03HW.dta", clear',
    'summarize wage, meanonly',
    'display "WAGE_MEAN=" %18.10f r(mean)',
    'use "lec08_hw_data3.dta", clear',
    'merge m:1 shop_id using "lec08_hw_data4.dta"',
    'sort id shop_id',
    'save "merged_shops.dta", replace'
  ), s)
  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  hw3_df <- haven::read_dta(hw3)
  expect_equal(get_val(res$output, "WAGE_MEAN"), mean(hw3_df$wage, na.rm = TRUE), tolerance = 1e-6)

  m_got <- haven::read_dta(file.path(workdir, "merged_shops.dta"))
  d3_df <- haven::read_dta(d3)
  d4_df <- haven::read_dta(d4)
  m_ref <- merge(d3_df, d4_df, by = "shop_id", all = TRUE)
  expect_identical(nrow(m_got), nrow(m_ref))
  expect_equal(sum(m_got$price, na.rm = TRUE), sum(d3_df$price, na.rm = TRUE))
})
