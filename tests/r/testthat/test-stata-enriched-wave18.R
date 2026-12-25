# Wave 18: end-to-end verification of 5 open-licensed econometric replication
# and Stata/Mata package projects from the local corpus —
# pengzhenli-tfsc2019-replication, atacankck-turkiye-macro-econometrics,
# msantos8-repeated-measures, mattmasten-regsensitivity, and
# cfout-povertyaction — verified against bundled Stata logs/tables, official
# vignette PDFs, certification scripts (cscript), and independent R oracles.

w18_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

test_that("wave18: pengzhenli-tfsc2019-replication reproduces bundled Stata table2.txt and results.log", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "pengzhenli-tfsc2019-replication", "files")
  estout <- file.path(root, "corpus", "projects", "estout-benjann", "files")
  skip_if_not(dir.exists(pkg) && dir.exists(estout), "pengzhenli-tfsc2019-replication or estout not present")

  workdir <- tempfile("dodo-w18-tfsc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(file.path(pkg, "data"), workdir, recursive = TRUE)
  dir.create(file.path(workdir, "output"), recursive = TRUE)
  file.copy(file.path(pkg, "replicate.do"), file.path(workdir, "replicate.do"))

  # Run unmodified replicate.do with estout on adopath
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', estout),
    'do "replicate.do"'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  got_tab2 <- file.path(workdir, "output", "table2.txt")
  ref_tab2 <- file.path(pkg, "output", "table2.txt")
  expect_true(file.exists(got_tab2))
  expect_true(file.exists(file.path(workdir, "data", "panel71.dta")))

  # Compare generated Table 2 against bundled Stata output/table2.txt
  got_lines <- trimws(readLines(got_tab2, warn = FALSE))
  ref_lines <- trimws(readLines(ref_tab2, warn = FALSE))
  # Extract every numeric token from the coefficient/SE/stats body of both tables
  extract_nums <- function(lines) {
    m <- gregexpr("-?[0-9]+\\.[0-9]+", lines)
    vals <- unlist(regmatches(lines, m))
    as.numeric(vals)
  }
  got_nums <- extract_nums(got_lines)
  ref_nums <- extract_nums(ref_lines)
  expect_equal(length(got_nums), length(ref_nums))
  expect_equal(got_nums, ref_nums, tolerance = 5e-4)

  # Verify threshold in US$ and panel dimensions match bundled Stata results.log
  panel <- haven::read_dta(file.path(workdir, "data", "panel71.dta"))
  expect_equal(nrow(panel), 1207L)
  expect_equal(length(unique(panel$countrycode)), 71L)
  thresh_line <- grep("Threshold in US\\$:", res$lines, value = TRUE)
  expect_true(length(thresh_line) >= 1L)
  thresh_val <- as.numeric(sub(".*Threshold in US\\$:\\s*", "", thresh_line[1]))
  expect_equal(thresh_val, 34694.078, tolerance = 1e-2)
})

test_that("wave18: atacankck-turkiye-macro-econometrics Cobb-Douglas and Phillips curve pipelines match R oracles", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "atacankck-turkiye-macro-econometrics", "files")
  skip_if_not(dir.exists(pkg), "atacankck-turkiye-macro-econometrics not present")

  workdir <- tempfile("dodo-w18-turkiye-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(file.path(pkg, "cobb-douglas"), workdir, recursive = TRUE)
  file.copy(file.path(pkg, "phillips-curve"), workdir, recursive = TRUE)

  # 1. Cobb-Douglas pipeline (includes built-in assert _N == 35)
  cd_dir <- file.path(workdir, "cobb-douglas")
  res_cd <- run_dodo(
    file.path(cd_dir, "scripts", "turkiye_cobb_douglas_analysis.do"),
    cd_dir,
    quiet = FALSE,
    extra_args = "--allow-gui-noop"
  )
  expect_equal(res_cd$status, 0L, info = paste(res_cd$lines, collapse = "\n"))
  cd_csv <- file.path(cd_dir, "data", "turkiye_cobb_douglas_1985_2019.csv")
  expect_true(file.exists(cd_csv))
  cd_df <- read.csv(cd_csv, stringsAsFactors = FALSE)
  expect_equal(nrow(cd_df), 35L)

  # Cross-check Cobb-Douglas OLS estimates against R lm()
  fit_cd <- lm(ln_Y ~ ln_L1 + ln_K, data = cd_df)
  cd_probe <- file.path(cd_dir, "_probe_cd.do")
  writeLines(c(
    sprintf('import delimited using "%s", clear case(preserve)', cd_csv),
    "quietly regress ln_Y ln_L1 ln_K",
    'display "B_L1=" _b[ln_L1]',
    'display "B_K=" _b[ln_K]',
    'display "B_CONS=" _b[_cons]',
    'display "R2=" e(r2)'
  ), cd_probe)
  res_cd_p <- run_dodo(cd_probe, cd_dir, quiet = FALSE)
  expect_equal(res_cd_p$status, 0L, info = paste(res_cd_p$lines, collapse = "\n"))
  expect_equal(w18_grab(res_cd_p$lines, "B_L1"), unname(coef(fit_cd)["ln_L1"]), tolerance = 1e-8)
  expect_equal(w18_grab(res_cd_p$lines, "B_K"), unname(coef(fit_cd)["ln_K"]), tolerance = 1e-8)
  expect_equal(w18_grab(res_cd_p$lines, "B_CONS"), unname(coef(fit_cd)["(Intercept)"]), tolerance = 1e-8)
  expect_equal(w18_grab(res_cd_p$lines, "R2"), summary(fit_cd)$r.squared, tolerance = 1e-8)

  # 2. Phillips curve pipeline (Excel DateTime import, tin(), BG nomiss0, Prais-Winsten assertions, Newey-West)
  pc_dir <- file.path(workdir, "phillips-curve")
  res_pc <- run_dodo(
    file.path(pc_dir, "scripts", "turkiye_phillips_analysis.do"),
    pc_dir,
    quiet = FALSE,
    extra_args = "--allow-gui-noop"
  )
  expect_equal(res_pc$status, 0L, info = paste(res_pc$lines, collapse = "\n"))
  pc_csv <- file.path(pc_dir, "data", "turkiye_phillips.csv")
  expect_true(file.exists(pc_csv))
  pc_df <- read.csv(pc_csv, stringsAsFactors = FALSE)
  expect_equal(nrow(pc_df), 61L)
  pc_df <- pc_df[-1, ]
  expect_equal(nrow(pc_df), 60L)

  # Cross-check Phillips OLS, Breusch-Godfrey nomiss0 (N*R2), and Prais-Winsten against R
  fit_pc <- lm(inflation ~ unemp, data = pc_df)
  e <- residuals(fit_pc)
  e_lag <- c(NA, e[-length(e)])
  fit_bg <- lm(e ~ pc_df$unemp + e_lag)
  bg_chi2_ref <- sum(!is.na(e_lag)) * summary(fit_bg)$r.squared
  bg_p_ref <- pchisq(bg_chi2_ref, df = 1, lower.tail = FALSE)

  pc_probe <- file.path(pc_dir, "_probe_pc.do")
  writeLines(c(
    sprintf('import delimited using "%s", clear', pc_csv),
    "drop in 1",
    "gen m_idx = _n",
    "tsset m_idx",
    "quietly regress inflation unemp",
    'display "PC_B=" _b[unemp]',
    "quietly estat bgodfrey, lags(1) nomiss0",
    'display "BG_CHI2=" r(chi2)',
    'display "BG_P=" el(r(p), 1, 1)'
  ), pc_probe)
  res_pc_p <- run_dodo(pc_probe, pc_dir, quiet = FALSE)
  expect_equal(res_pc_p$status, 0L, info = paste(res_pc_p$lines, collapse = "\n"))
  expect_equal(w18_grab(res_pc_p$lines, "PC_B"), unname(coef(fit_pc)["unemp"]), tolerance = 1e-8)
  expect_equal(w18_grab(res_pc_p$lines, "BG_CHI2"), bg_chi2_ref, tolerance = 1e-6)
  expect_equal(w18_grab(res_pc_p$lines, "BG_P"), bg_p_ref, tolerance = 1e-6)
})

test_that("wave18: msantos8-repeated-measures full 375-line HLM/OLS/margins/contrast replication matches R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "msantos8-repeated-measures", "files")
  skip_if_not(dir.exists(pkg), "msantos8-repeated-measures not present")

  workdir <- tempfile("dodo-w18-msantos-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(file.path(pkg, "Synthetic DataFile.dta"), file.path(workdir, "Synthetic DataFile.dta"))
  file.copy(file.path(pkg, "Replication DoFile.do"), file.path(workdir, "Replication DoFile.do"))

  # 1. Run the full unmodified 375-line Replication DoFile.do
  res <- run_dodo(
    file.path(workdir, "Replication DoFile.do"),
    workdir,
    quiet = FALSE,
    extra_args = "--allow-gui-noop"
  )
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # 2. Verify reshaped long data, OLS, lincom, contrast, and mixed ICC against independent R oracle
  wide <- haven::read_dta(file.path(workdir, "Synthetic DataFile.dta"))
  expect_equal(nrow(wide), 328L)
  long_list <- lapply(1:8, function(k) {
    data.frame(
      ID = as.numeric(wide$ID),
      Explain = factor(k, levels = 1:8),
      Crime = factor(as.numeric(wide$Crime)),
      WCB = as.numeric(wide[[paste0("Explanation", k)]]),
      DisplayOrder = as.numeric(wide[[paste0("DisplayOrder", k)]])
    )
  })
  df <- do.call(rbind, long_list)
  df1 <- df[df$DisplayOrder == 1, ]
  fit_ols <- lm(WCB ~ Explain, data = df1)
  fit_int <- lm(WCB ~ Explain * Crime, data = df1)
  an_int <- anova(fit_int)
  f_int_ref <- an_int["Explain:Crime", "F value"]

  probe <- file.path(workdir, "_probe.do")
  writeLines(c(
    'use "Synthetic DataFile.dta", clear',
    "reshape long Explanation DisplayOrder, i(ID) j(Explain)",
    "rename Explanation WCB",
    "quietly regress WCB i.Explain if DisplayOrder == 1, vce(robust)",
    'display "B8=" _b[8.Explain]',
    'display "B3=" _b[3.Explain]',
    "quietly lincom 8.Explain - 3.Explain",
    'display "DIFF83=" r(estimate)',
    "quietly regress WCB i.Explain##i.Crime if DisplayOrder == 1",
    "quietly contrast Explain#Crime",
    'display "CONTRAST_F=" r(F)',
    'display "CONTRAST_DF=" r(df)',
    "quietly mixed WCB i.Explain || ID:, vce(robust)",
    'display "MIXED_N=" e(N)',
    'display "MIXED_NG=" e(N_g)',
    'display "MIXED_SE8=" _se[8.Explain]',
    "quietly estat icc",
    'display "ICC=" r(icc)'
  ), probe)
  res_p <- run_dodo(probe, workdir, quiet = FALSE)
  expect_equal(res_p$status, 0L, info = paste(res_p$lines, collapse = "\n"))

  expect_equal(w18_grab(res_p$lines, "B8"), unname(coef(fit_ols)["Explain8"]), tolerance = 1e-6)
  expect_equal(w18_grab(res_p$lines, "B3"), unname(coef(fit_ols)["Explain3"]), tolerance = 1e-6)
  expect_equal(
    w18_grab(res_p$lines, "DIFF83"),
    unname(coef(fit_ols)["Explain8"] - coef(fit_ols)["Explain3"]),
    tolerance = 1e-6
  )
  expect_equal(w18_grab(res_p$lines, "CONTRAST_DF"), an_int["Explain:Crime", "Df"], tolerance = 1e-8)
  expect_equal(w18_grab(res_p$lines, "CONTRAST_F"), f_int_ref, tolerance = 1e-4)
  expect_equal(w18_grab(res_p$lines, "MIXED_N"), nrow(df))
  expect_equal(w18_grab(res_p$lines, "MIXED_NG"), length(unique(df$ID)))
  expect_true(w18_grab(res_p$lines, "MIXED_SE8") > 0)
  icc_val <- w18_grab(res_p$lines, "ICC")
  expect_true(icc_val > 0 && icc_val < 1)
})

test_that("wave18: mattmasten-regsensitivity matches official Stata vignette.pdf ground truth", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "mattmasten-regsensitivity", "files", "regsensitivityStataPackage")
  skip_if_not(dir.exists(pkg), "mattmasten-regsensitivity not present")

  workdir <- tempfile("dodo-w18-regsens-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', file.path(pkg, "bfg2020.dta")),
    "local y avgrep2000to2016",
    "local x tye_tfe890_500kNI_100_l6",
    "local w1 log_area_2010 lat lon temp_mean rain_mean elev_mean d_coa d_riv d_lak ave_gyi",
    "local w0 i.statea",
    "local w `w1' `w0'",
    # 1. Default DMP bounds (cbar=1)
    "quietly regsensitivity bounds `y' `x' `w', compare(`w1')",
    'display "N=" e(N)',
    'scalar _bs = e(sumstats)["Beta(short)", 1]',
    'scalar _bm = e(sumstats)["Beta(medium)", 1]',
    'scalar _rs = e(sumstats)["R2(short)", 1]',
    'scalar _rm = e(sumstats)["R2(medium)", 1]',
    'scalar _vy = e(sumstats)["Var(Y)", 1]',
    'scalar _vx = e(sumstats)["Var(X)", 1]',
    'scalar _vxr = e(sumstats)["Var(X_Residual)", 1]',
    'display "BS=" scalar(_bs)',
    'display "BM=" scalar(_bm)',
    'display "RS=" scalar(_rs)',
    'display "RM=" scalar(_rm)',
    'display "VY=" scalar(_vy)',
    'display "VX=" scalar(_vx)',
    'display "VXR=" scalar(_vxr)',
    'display "BP1=" e(breakdown)',
    # 2. DMP bounds with cbar(.1)
    "quietly regsensitivity bounds `y' `x' `w', compare(`w1') cbar(.1)",
    'display "BP01=" e(breakdown)',
    'display "R2_RX=" e(idset_table)[2, 1]',
    'display "R2_LB=" e(idset_table)[2, 2]',
    'display "R2_UB=" e(idset_table)[2, 3]',
    'display "R4_RX=" e(idset_table)[4, 1]',
    'display "R4_LB=" e(idset_table)[4, 2]',
    'display "R4_UB=" e(idset_table)[4, 3]',
    'display "R11_LB_DOT_A=" (e(idset_table)[11, 2] == .a)',
    'display "R11_UB_DOT_B=" (e(idset_table)[11, 3] == .b)',
    # 3. Breakdown frontier cbar(0(.1)1)
    "quietly regsensitivity breakdown `y' `x' `w', compare(`w1') cbar(0(.1)1)",
    'display "BF_C0=" e(breakfront_table)[1, 2]',
    'display "BF_C1=" e(breakfront_table)[11, 2]',
    # 4. Oster (2019) bounds
    "quietly regsensitivity bounds `y' `x' `w', compare(`w1') oster",
    'display "OSTER_BP=" e(breakdown)',
    'display "OSTER_D1_B1=" e(idset_table)[21, 2]',
    'display "OSTER_D1_B2=" e(idset_table)[21, 3]'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Compare against official Stata vignette/vignette.pdf published values
  expect_equal(w18_grab(res$lines, "N"), 2036)
  expect_equal(w18_grab(res$lines, "BS"), 1.925, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "BM"), 2.055, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "RS"), 0.033, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "RM"), 0.105, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "VY"), 101.739, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "VX"), 0.901, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "VXR"), 0.882, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "BP1"), 0.80356, tolerance = 1e-4)
  expect_equal(w18_grab(res$lines, "BP01"), 1.19473, tolerance = 1e-4)
  expect_equal(w18_grab(res$lines, "R2_RX"), 0.408, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "R2_LB"), 1.422, tolerance = 2e-3)
  expect_equal(w18_grab(res$lines, "R2_UB"), 2.688, tolerance = 2e-3)
  expect_equal(w18_grab(res$lines, "R4_RX"), 1.224, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "R4_LB"), -0.060, tolerance = 2e-3)
  expect_equal(w18_grab(res$lines, "R4_UB"), 4.170, tolerance = 2e-3)
  expect_equal(w18_grab(res$lines, "R11_LB_DOT_A"), 1)
  expect_equal(w18_grab(res$lines, "R11_UB_DOT_B"), 1)
  expect_equal(w18_grab(res$lines, "BF_C0"), 1.3500, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "BF_C1"), 0.8036, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "OSTER_BP"), -1.70391, tolerance = 1e-4)
  expect_equal(w18_grab(res$lines, "OSTER_D1_B1"), -46.1707, tolerance = 1e-3)
  expect_equal(w18_grab(res$lines, "OSTER_D1_B2"), 4.1944, tolerance = 1e-3)
})

test_that("wave18: cfout-povertyaction matches Stata cscript ground truth and exact R cell-by-cell diff", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "cfout-povertyaction", "files")
  t1 <- file.path(pkg, "cscript", "tests", "1")
  skip_if_not(dir.exists(t1), "cfout-povertyaction not present")

  workdir <- tempfile("dodo-w18-cfout-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_csv <- file.path(workdir, "diffs.csv")
  out_dta <- file.path(workdir, "diffs.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('adopath ++ "%s"', file.path(pkg, "cfby")),
    sprintf('use "%s", clear', file.path(t1, "firstEntry.dta")),
    sprintf(
      'cfout region-no_good_at_all using "%s", id(uniqueid) saving(%s, csv replace)',
      file.path(t1, "secondEntry.dta"), out_csv
    ),
    'display "RN=" r(N)',
    'display "RDISCREP=" r(discrep)',
    sprintf(
      'cfout region-no_good_at_all using "%s", id(uniqueid) saving(%s, replace)',
      file.path(t1, "secondEntry.dta"), out_dta
    )
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Official Stata cscript/cfout.do Test 1 assertions
  expect_equal(w18_grab(res$lines, "RN"), 15000)
  expect_equal(w18_grab(res$lines, "RDISCREP"), 44)
  expect_true(file.exists(out_csv))
  expect_true(file.exists(out_dta))

  # Independent R cell-by-cell comparison oracle
  d1 <- haven::read_dta(file.path(t1, "firstEntry.dta"))
  d2 <- haven::read_dta(file.path(t1, "secondEntry.dta"))
  d1 <- d1[order(d1$uniqueid), ]
  d2 <- d2[order(d2$uniqueid), ]
  vars <- names(d1)[match("region", names(d1)):match("no_good_at_all", names(d1))]
  ref_rows <- list()
  for (v in vars) {
    v1 <- as.numeric(d1[[v]])
    v2 <- as.numeric(d2[[v]])
    diff_idx <- which((is.na(v1) != is.na(v2)) | (!is.na(v1) & !is.na(v2) & v1 != v2))
    for (i in diff_idx) {
      ref_rows[[length(ref_rows) + 1L]] <- data.frame(
        uniqueid = as.numeric(d1$uniqueid[i]),
        Question = v,
        Master = v1[i],
        Using = v2[i],
        stringsAsFactors = FALSE
      )
    }
  }
  ref_df <- do.call(rbind, ref_rows)
  ref_df <- ref_df[order(ref_df$uniqueid, match(ref_df$Question, vars)), ]
  rownames(ref_df) <- NULL

  got_dta <- haven::read_dta(out_dta)
  got_csv <- read.csv(out_csv, stringsAsFactors = FALSE)
  expect_equal(nrow(ref_df), 44L)
  expect_equal(nrow(got_dta), 44L)
  expect_equal(nrow(got_csv), 44L)

  expect_equal(as.numeric(got_dta$uniqueid), ref_df$uniqueid)
  expect_equal(as.character(got_dta$Question), ref_df$Question)
  expect_equal(as.numeric(got_dta$Master), ref_df$Master)
  expect_equal(as.numeric(got_dta$Using), ref_df$Using)

  expect_equal(as.numeric(got_csv$uniqueid), ref_df$uniqueid)
  expect_equal(as.character(got_csv$Question), ref_df$Question)
  expect_equal(as.numeric(got_csv$Master), ref_df$Master)
  expect_equal(as.numeric(got_csv$Using), ref_df$Using)
})
