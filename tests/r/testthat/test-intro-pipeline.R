test_that("intro-to-stata pipeline 02_cleaning_missings -> 03_generate_variables matches ground truth", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script_02), "02_cleaning_missings.do not present")
  skip_if_not(file.exists(script_03), "03_generate_variables.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-pipeline-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_02 <- run_dodo(
    script = script_02,
    workdir = workdir,
    ignore_cd = TRUE,
    username = "adefebriady",
    quiet = TRUE
  )
  expect_identical(res_02$status, 0L, info = res_02$output)

  res_03 <- run_dodo(
    script = script_03,
    workdir = workdir,
    ignore_cd = TRUE,
    username = "adefebriady",
    quiet = TRUE
  )
  expect_identical(res_03$status, 0L, info = res_03$output)

  out_dta <- file.path(workdir, "data", "simulated", "wage_survey_clean.dta")
  expect_true(file.exists(out_dta))

  actual <- haven::read_dta(out_dta)
  raw <- haven::read_dta(raw_dta)

  # Independently compute ground-truth expectations in R from wage_survey_raw.dta
  hwage <- as.numeric(raw$hwage)
  hwage[!is.na(hwage) & (hwage > 1000000 | hwage <= 100)] <- NA_real_

  schooling <- as.numeric(raw$schooling)
  schooling[!is.na(schooling) & schooling < 0] <- NA_real_

  age <- as.numeric(raw$age)
  province <- as.numeric(raw$province)

  # 1. lhwage = ln(hwage)
  expect_equal(as.numeric(actual$lhwage), log(hwage), tolerance = 1e-12)
  expect_identical(
    attr(actual$lhwage, "label", exact = TRUE),
    "Log hourly wage (rebuilt after cleaning)"
  )

  # 2. exper = age - schooling - 6 (byte)
  expect_identical(as.numeric(actual$exper), age - schooling - 6)
  expect_identical(
    attr(actual$exper, "label", exact = TRUE),
    "Potential experience (age - schooling - 6)"
  )

  # 3. finished_hs = schooling >= 12 if !missing(schooling)
  expected_hs <- ifelse(is.na(schooling), NA_real_, as.numeric(schooling >= 12))
  expect_identical(as.numeric(actual$finished_hs), expected_hs)

  # 4. prov_wage = province mean of hwage (egen double prov_wage = mean(hwage), by(province))
  prov_means <- tapply(hwage, province, mean, na.rm = TRUE)
  expected_prov_wage <- as.numeric(prov_means[as.character(province)])
  expect_equal(as.numeric(actual$prov_wage), expected_prov_wage, tolerance = 1e-12)

  # 5. agegroup (1: <22, 2: 22..28, 3: >=29) + value labels agelbl
  expected_agegroup <- ifelse(age < 22, 1, ifelse(age < 29, 2, 3))
  expect_identical(as.numeric(haven::zap_labels(actual$agegroup)), expected_agegroup)
  expect_identical(
    attr(actual$agegroup, "labels", exact = TRUE),
    c("15-21" = 1, "22-28" = 2, "29-35" = 3)
  )
})

test_that("intro-to-stata extension module_B_merge_append.do runs end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  script_b <- file.path(project_dir, "extensions", "module_B_merge_append.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script_b), "module_B_merge_append.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-modb-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_02 <- run_dodo(script_02, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_02$status, 0L, info = res_02$output)

  res_03 <- run_dodo(script_03, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_03$status, 0L, info = res_03$output)

  res_b <- run_dodo(script_b, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_b$status, 0L, info = res_b$output)

  # Module B cleans up its temporary datasets at the end
  expect_false(file.exists(file.path(workdir, "data", "simulated", "tmp_urban.dta")))
  expect_false(file.exists(file.path(workdir, "data", "simulated", "tmp_rural.dta")))
  expect_false(file.exists(file.path(workdir, "data", "simulated", "tmp_province.dta")))
})

test_that("intro-to-stata master pipeline module_E_project_structure.do (02 -> 03 -> 04) runs end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  master_do <- file.path(project_dir, "extensions", "module_E_project_structure.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(master_do), "module_E_project_structure.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-master-")
  dir.create(file.path(workdir, "code"), recursive = TRUE)
  dir.create(file.path(workdir, "extensions"), recursive = TRUE)
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  for (f in c("02_cleaning_missings.do", "03_generate_variables.do", "04_mincer_regression.do")) {
    file.copy(file.path(project_dir, "code", f), file.path(workdir, "code", f))
  }
  file.copy(master_do, file.path(workdir, "extensions", "module_E_project_structure.do"))
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res <- run_dodo(
    script = file.path(workdir, "extensions", "module_E_project_structure.do"),
    workdir = workdir,
    ignore_cd = TRUE,
    username = "adefebriady",
    quiet = TRUE
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(workdir, "data", "simulated", "wage_survey_clean.dta")))
})

test_that("intro-to-stata extension module_A_loops_locals.do runs end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  script_a <- file.path(project_dir, "extensions", "module_A_loops_locals.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script_a), "module_A_loops_locals.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-moda-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_02 <- run_dodo(script_02, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_02$status, 0L, info = res_02$output)
  res_03 <- run_dodo(script_03, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_03$status, 0L, info = res_03$output)

  res_a <- run_dodo(script_a, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_a$status, 0L, info = res_a$output)
})

test_that("intro-to-stata 00_smoke_test.do and module_C_endogeneity.do run end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_00 <- file.path(project_dir, "code", "00_smoke_test.do")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  script_c <- file.path(project_dir, "extensions", "module_C_endogeneity.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script_00), "00_smoke_test.do not present")
  skip_if_not(file.exists(script_c), "module_C_endogeneity.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-00-c-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_00 <- run_dodo(script_00, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_00$status, 0L, info = res_00$output)
  expect_true(file.exists(file.path(workdir, "my_first_log.log")))

  res_02 <- run_dodo(script_02, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_02$status, 0L, info = res_02$output)
  res_03 <- run_dodo(script_03, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_03$status, 0L, info = res_03$output)
  res_c <- run_dodo(script_c, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_c$status, 0L, info = res_c$output)
})

test_that("intro-to-stata 01_open_inspect.do runs with --allow-gui-noop and rejects without it", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_01 <- file.path(project_dir, "code", "01_open_inspect.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(file.exists(script_01), "01_open_inspect.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-01-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_strict <- run_dodo(script_01, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_true(res_strict$status != 0L)

  res_noop <- run_dodo(
    script_01,
    workdir = workdir,
    ignore_cd = TRUE,
    username = "adefebriady",
    extra_args = c("--allow-gui-noop")
  )
  expect_identical(res_noop$status, 0L, info = res_noop$output)
})

test_that("intro-to-stata simulate_data.do and exercises/solutions/solutions.do run end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  sim_do <- file.path(project_dir, "code", "simulate_data.do")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  sol_do <- file.path(project_dir, "exercises", "solutions", "solutions.do")

  skip_if_not(file.exists(sim_do), "simulate_data.do not present")
  skip_if_not(file.exists(sol_do), "solutions.do not present")

  workdir <- tempfile("dodo-intro-sim-sol-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  res_sim <- run_dodo(sim_do, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_sim$status, 0L, info = res_sim$output)
  sim_dta <- file.path(workdir, "data", "simulated", "wage_survey_raw.dta")
  expect_true(file.exists(sim_dta))
  sim_df <- haven::read_dta(sim_dta)
  expect_identical(nrow(sim_df), 8000L)
  expect_identical(ncol(sim_df), 11L)

  res_02 <- run_dodo(script_02, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_02$status, 0L, info = res_02$output)
  res_03 <- run_dodo(script_03, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_03$status, 0L, info = res_03$output)
  res_sol <- run_dodo(sol_do, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_sol$status, 0L, info = res_sol$output)
})

test_that("intro-to-stata 99_instructor_check.do, make_classroom_data.do, and session.do run end-to-end", {
  root <- repo_root()
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")
  check_do <- file.path(project_dir, "code", "99_instructor_check.do")
  make_cls_do <- file.path(project_dir, "classroom", "make_classroom_data.do")
  session_do <- file.path(project_dir, "classroom", "session.do")

  skip_if_not(file.exists(check_do), "99_instructor_check.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-cls-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  dir.create(file.path(workdir, "classroom"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  res_chk <- run_dodo(check_do, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_chk$status, 0L, info = res_chk$output)

  res_mk <- run_dodo(make_cls_do, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_mk$status, 0L, info = res_mk$output)
  expect_true(file.exists(file.path(workdir, "classroom", "wage_survey.dta")))

  res_sess <- run_dodo(
    session_do,
    workdir = file.path(workdir, "classroom"),
    ignore_cd = TRUE,
    username = "adefebriady",
    extra_args = c("--allow-gui-noop")
  )
  expect_identical(res_sess$status, 0L, info = res_sess$output)
})

test_that("intro-to-stata module_D_export_results.do runs end-to-end with real unmodified SSC estout (15/15)", {
  root <- repo_root()
  estout_dir <- file.path(root, ".dodo", "packages", "estout")
  project_dir <- file.path(root, "corpus", "projects", "intro-to-stata", "files")
  script_02 <- file.path(project_dir, "code", "02_cleaning_missings.do")
  script_03 <- file.path(project_dir, "code", "03_generate_variables.do")
  script_d <- file.path(project_dir, "extensions", "module_D_export_results.do")
  raw_dta <- file.path(project_dir, "data", "simulated", "wage_survey_raw.dta")

  skip_if_not(dir.exists(estout_dir), ".dodo/packages/estout not synced locally")
  skip_if_not(file.exists(script_d), "module_D_export_results.do not present")
  skip_if_not(file.exists(raw_dta), "wage_survey_raw.dta not present")

  workdir <- tempfile("dodo-intro-modd-")
  dir.create(file.path(workdir, "data", "simulated"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(raw_dta, file.path(workdir, "data", "simulated", "wage_survey_raw.dta"))

  writeLines(c(
    '[project]',
    'name = "intro_mod_d"',
    '',
    '[runtime]',
    'ignore_cd = true',
    'username = "adefebriady"',
    '',
    '[packages]',
    sprintf('adopath = ["%s"]', normalizePath(estout_dir, winslash = "/"))
  ), file.path(workdir, "dodo-config.toml"))

  res_02 <- run_dodo(script_02, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_02$status, 0L, info = res_02$output)
  res_03 <- run_dodo(script_03, workdir = workdir, ignore_cd = TRUE, username = "adefebriady")
  expect_identical(res_03$status, 0L, info = res_03$output)

  res_d <- run_dodo(script_d, workdir = workdir, ignore_cd = TRUE, username = "adefebriady", quiet = FALSE)
  expect_identical(res_d$status, 0L, info = res_d$output)
  expect_true(grepl("Bivariate", res_d$output, fixed = TRUE))
  expect_true(grepl("Controls", res_d$output, fixed = TRUE))
  expect_true(grepl("Interaction", res_d$output, fixed = TRUE))
  expect_true(grepl("Module D done", res_d$output, fixed = TRUE))

  rtf_path <- file.path(workdir, "results", "mincer_table.rtf")
  expect_true(file.exists(rtf_path))
  rtf <- paste(readLines(rtf_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("{\\rtf1\\ansi\\deff0", rtf, fixed = TRUE))
  expect_true(grepl("Returns to schooling by childhood poverty", rtf, fixed = TRUE))
  expect_true(grepl("Simulated data. OLS estimates", rtf, fixed = TRUE))
  expect_true(grepl("schooling", rtf, fixed = TRUE))
  expect_true(grepl("1.cpoor#c.schooling", rtf, fixed = TRUE))
  expect_true(grepl("7785", rtf, fixed = TRUE))

  # Independently fit all three OLS models in R and verify exact coefficients, SEs, stars, and N
  clean_df <- haven::read_dta(file.path(workdir, "data", "simulated", "wage_survey_clean.dta"))
  m1_fit <- lm(lhwage ~ schooling, data = clean_df)
  m2_fit <- lm(
    lhwage ~ schooling + female + urban + age + I(age^2) + factor(province),
    data = clean_df
  )
  m3_fit <- lm(
    lhwage ~ schooling * factor(cpoor) + female + urban + age + I(age^2) + factor(province),
    data = clean_df
  )
  s1 <- summary(m1_fit)$coefficients
  s2 <- summary(m2_fit)$coefficients
  s3 <- summary(m3_fit)$coefficients

  expect_identical(stats::nobs(m1_fit), 7785L)
  expect_identical(stats::nobs(m2_fit), 7785L)
  expect_identical(stats::nobs(m3_fit), 7785L)

  # Exact coefficients + RTF superscript *** significance stars (all p < 0.01 -> {\super ***})
  expect_true(s1["schooling", "Pr(>|t|)"] < 0.01)
  expect_true(s2["schooling", "Pr(>|t|)"] < 0.01)
  expect_true(s3["schooling", "Pr(>|t|)"] < 0.01)
  expect_true(s3["schooling:factor(cpoor)1", "Pr(>|t|)"] < 0.01)

  expect_true(grepl(paste0(sprintf("%.4f", s1["schooling", "Estimate"]), "{\\super ***}"), rtf, fixed = TRUE))
  expect_true(grepl(paste0(sprintf("%.4f", s2["schooling", "Estimate"]), "{\\super ***}"), rtf, fixed = TRUE))
  expect_true(grepl(paste0(sprintf("%.4f", s3["schooling", "Estimate"]), "{\\super ***}"), rtf, fixed = TRUE))
  expect_true(grepl(paste0(sprintf("%.4f", s3["schooling:factor(cpoor)1", "Estimate"]), "{\\super ***}"), rtf, fixed = TRUE))

  # Exact standard errors in parentheses (esttab a2 format -> 5 decimals for ~0.002..0.005)
  expect_true(grepl(sprintf("(%.5f)", s1["schooling", "Std. Error"]), rtf, fixed = TRUE))
  expect_true(grepl(sprintf("(%.5f)", s2["schooling", "Std. Error"]), rtf, fixed = TRUE))
  expect_true(grepl(sprintf("(%.5f)", s3["schooling", "Std. Error"]), rtf, fixed = TRUE))
  expect_true(grepl(sprintf("(%.5f)", s3["schooling:factor(cpoor)1", "Std. Error"]), rtf, fixed = TRUE))

  # Nuisance controls must be excluded by keep(schooling 1.cpoor#c.schooling)
  expect_false(grepl("female", rtf, fixed = TRUE))
  expect_false(grepl("2.province", rtf, fixed = TRUE))
})
