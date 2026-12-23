test_that("eu-regional-ageing-productivity-stata 00_setup_import, build_fe_samples, 01, 04, 05, 06 match Stata 19 ground truth", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "eu-regional-ageing-productivity-stata", "files")
  skip_if_not(file.exists(file.path(src, "data", "REG_lf_reg.csv")), "eu-regional-ageing data not present")

  tmp <- tempfile("dodo-eu-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  file.copy(file.path(src, "data"), tmp, recursive = TRUE)
  file.copy(file.path(src, "do"), tmp, recursive = TRUE)
  file.copy(file.path(src, "benchmarks"), tmp, recursive = TRUE)
  dir.create(file.path(tmp, "output", "logs"), recursive = TRUE)
  dir.create(file.path(tmp, "output", "estimates"), recursive = TRUE)

  # Run 00_setup_import.do -> build_fe_samples.do -> 01_baseline_models.do -> 04_endogeneity_test.do -> 05_first_stage_iv.do -> 06_fe_2sls.do
  runner <- file.path(tmp, "run_eu.do")
  writeLines(c(
    'version 19.0',
    'clear all',
    'set more off',
    'set type double',
    sprintf('global STATA_ROOT "%s"', tmp),
    'global outcome ln_prod_real_gva_per_hour',
    'global controls share_agri share_industry tertiary_education log_capital_labor_ratio_lag',
    'do "${STATA_ROOT}/do/00_setup_import.do"',
    'do "${STATA_ROOT}/do/lib/build_fe_samples.do"',
    'do "${STATA_ROOT}/do/lib/record_result.do"',
    'tempname result_handle key_handle',
    'global RESULTS_HANDLE `result_handle\'',
    'global KEYS_HANDLE `key_handle\'',
    'postfile ${RESULTS_HANDLE} str20 analysis str3 ageing_definition str32 model ///',
    '    str20 variant str32 term double(stata_beta stata_se stata_t stata_p ///',
    '    stata_n stata_regions stata_years year_min year_max model_rank test_df ///',
    '    r2_overall adj_r2_overall rmse_residual first_stage_F cluster_multiplier) ///',
    '    str244 notes using "${STATA_ROOT}/output/stata_results.dta", replace',
    'postfile ${KEYS_HANDLE} str20 analysis str3 ageing_definition str32 model ///',
    '    str20 variant str4 geo int year using "${STATA_ROOT}/output/stata_sample_keys.dta", replace',
    'do "${STATA_ROOT}/do/01_baseline_models.do"',
    'do "${STATA_ROOT}/do/04_endogeneity_test.do"',
    'do "${STATA_ROOT}/do/05_first_stage_iv.do"',
    'do "${STATA_ROOT}/do/06_fe_2sls.do"',
    'postclose ${RESULTS_HANDLE}',
    'postclose ${KEYS_HANDLE}'
  ), runner)

  res <- run_dodo(runner, workdir = tmp, quiet = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  # 1. Exact match on data_audit.csv against Stata 19 ground truth
  audit_got <- read.csv(file.path(tmp, "output", "data_audit.csv"))
  audit_ref <- read.csv(file.path(src, "output", "data_audit.csv"))
  expect_equal(audit_got, audit_ref)

  # 2. Compare OLS, FE, control-function, first-stage IV, and FE-2SLS estimates against Stata 19 ground truth!
  got <- haven::read_dta(file.path(tmp, "output", "stata_results.dta"))
  ref <- read.csv(file.path(src, "output", "stata_results.csv"))

  check_row <- function(analysis, def, model, variant, tol_beta = 1e-6, tol_se = 1e-5) {
    g <- got[got$analysis == analysis & got$ageing_definition == def & got$model == model & got$variant == variant, ]
    r <- ref[ref$analysis == analysis & ref$ageing_definition == def & ref$model == model & ref$variant == variant, ]
    expect_identical(nrow(g), 1L, info = paste(analysis, def, model, variant))
    expect_identical(nrow(r), 1L, info = paste(analysis, def, model, variant))
    expect_equal(as.numeric(g$stata_beta), as.numeric(r$stata_beta), tolerance = tol_beta, info = paste(analysis, def, model, variant, "beta"))
    expect_equal(as.numeric(g$stata_se), as.numeric(r$stata_se), tolerance = tol_se, info = paste(analysis, def, model, variant, "se"))
    expect_equal(as.numeric(g$stata_n), as.numeric(r$stata_n), info = paste(analysis, def, model, variant, "N"))
  }

  for (def in c("LF", "EMP")) {
    check_row("baseline", def, "pooled_ageing", "ols_hc1")
    check_row("baseline", def, "pooled_controls", "ols_hc1")
    check_row("baseline", def, "fe", "stata")
    check_row("endogeneity", def, "control_function", "stata")
    check_row("first_stage", def, "first_stage", "stata")
    check_row("iv", def, "same_sample_ols", "stata")
    check_row("iv", def, "fe_2sls", "stata_default")
    check_row("iv", def, "fe_2sls", "stata")
  }
})
