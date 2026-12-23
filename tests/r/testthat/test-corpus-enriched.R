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
