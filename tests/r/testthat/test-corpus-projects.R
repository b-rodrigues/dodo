test_that("intro-stata-econ parts 1, 2, 3 match independent R oracles on auto, GSS_2022, municipalities, and coca_crops", {
  root <- repo_root()
  tut_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  auto_dta <- file.path(tut_dir, "auto.dta")
  gss_dta <- file.path(tut_dir, "GSS_2022.dta")
  mun_dta <- file.path(tut_dir, "municipalities.dta")
  coca_csv <- file.path(tut_dir, "coca_crops_2001-2022.csv")
  skip_if_not(file.exists(auto_dta) && file.exists(gss_dta) && file.exists(mun_dta) && file.exists(coca_csv), "intro-stata-econ data not present")

  workdir <- tempfile("dodo-intro-econ-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto_dta, file.path(workdir, "auto.dta"))
  file.copy(gss_dta, file.path(workdir, "GSS_2022.dta"))
  file.copy(mun_dta, file.path(workdir, "municipalities.dta"))
  file.copy(coca_csv, file.path(workdir, "coca_crops_2001-2022.csv"))

  # Part 1 & Part 3: auto.dta exploration + regressions (1. Data Exploration.do & 3. Regressions and Post-estimations.do)
  s1 <- file.path(workdir, "part1_and_3.do")
  writeLines(c(
    'clear all',
    'use auto, clear',
    'describe',
    'codebook',
    'list in 1/10',
    'summarize',
    'summarize price, detail',
    'tabulate foreign',
    'tabulate rep78 foreign, chi2',
    'bysort foreign: summarize price',
    'correlate price mpg weight length',
    'histogram price, frequency',
    'scatter price mpg',
    'assert _N == 74',
    'regress price weight foreign##c.mpg',
    'display "OLS_B_WT=" %18.10f _b[weight]',
    'display "OLS_B_FOR=" %18.10f _b[1.foreign]',
    'display "OLS_B_MPG=" %18.10f _b[mpg]',
    'display "OLS_B_INT=" %18.10f _b[1.foreign#c.mpg]',
    'display "OLS_B_CONS=" %18.10f _b[_cons]',
    'display "OLS_R2=" %18.10f e(r2)',
    'estat hettest',
    'display "HETTEST_CHI2=" %18.10f r(chi2)',
    'regress price weight foreign##c.mpg, robust',
    'display "ROB_SE_WT=" %18.10f _se[weight]',
    'display "ROB_SE_FOR=" %18.10f _se[1.foreign]',
    'display "ROB_SE_MPG=" %18.10f _se[mpg]',
    'display "ROB_SE_INT=" %18.10f _se[1.foreign#c.mpg]',
    'gen log_price = log(price)',
    'regress log_price weight foreign##c.mpg',
    'display "LOG_B_WT=" %18.10f _b[weight]'
  ), s1)
  r1 <- run_dodo(s1, workdir = workdir, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_identical(r1$status, 0L, info = r1$output)

  # Independent R lm() oracle for auto.dta regressions
  auto_df <- as.data.frame(haven::read_dta(auto_dta))
  auto_df$foreign <- as.numeric(auto_df$foreign)
  fit_ols <- lm(price ~ weight + foreign * mpg, data = auto_df)
  X <- model.matrix(fit_ols)
  u <- residuals(fit_ols)
  n_a <- nrow(X)
  k_a <- ncol(X)
  bread <- solve(crossprod(X))
  meat <- crossprod(X * u)
  hc1_se <- sqrt(diag((n_a / (n_a - k_a)) * (bread %*% meat %*% bread)))
  fit_log <- lm(log(price) ~ weight + foreign * mpg, data = auto_df)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  expect_equal(get_val(r1$output, "OLS_B_WT"), unname(coef(fit_ols)["weight"]), tolerance = 1e-6)
  expect_equal(get_val(r1$output, "OLS_B_FOR"), unname(coef(fit_ols)["foreign"]), tolerance = 1e-6)
  expect_equal(get_val(r1$output, "OLS_B_MPG"), unname(coef(fit_ols)["mpg"]), tolerance = 1e-6)
  expect_equal(get_val(r1$output, "OLS_B_INT"), unname(coef(fit_ols)["foreign:mpg"]), tolerance = 1e-6)
  expect_equal(get_val(r1$output, "OLS_B_CONS"), unname(coef(fit_ols)["(Intercept)"]), tolerance = 1e-6)
  expect_equal(get_val(r1$output, "OLS_R2"), summary(fit_ols)$r.squared, tolerance = 1e-6)
  expect_equal(get_val(r1$output, "ROB_SE_WT"), unname(hc1_se["weight"]), tolerance = 1e-5)
  expect_equal(get_val(r1$output, "ROB_SE_FOR"), unname(hc1_se["foreign"]), tolerance = 1e-5)
  expect_equal(get_val(r1$output, "ROB_SE_MPG"), unname(hc1_se["mpg"]), tolerance = 1e-5)
  expect_equal(get_val(r1$output, "ROB_SE_INT"), unname(hc1_se["foreign:mpg"]), tolerance = 1e-5)
  expect_equal(get_val(r1$output, "LOG_B_WT"), unname(coef(fit_log)["weight"]), tolerance = 1e-6)

  # Part 2: GSS_2022 voting preferences collapse + municipalities expand + coca_crops reshape long + merge 1:1
  s2 <- file.path(workdir, "part2.do")
  writeLines(c(
    'clear all',
    'use "GSS_2022.dta", clear',
    'rename wrkstat work_status',
    'rename OCC10 occupation',
    'generate high_education = educ >= 16',
    'gen conrinc_log = log(conrinc) if conrinc > 0',
    'generate age_educ_interaction = age * educ',
    'generate full_time = (work_status == 1)',
    'gen simple_work_status = .',
    'replace simple_work_status = 1 if inrange(work_status, 1, 3)',
    'replace simple_work_status = 2 if work_status == 4',
    'replace simple_work_status = 3 if inrange(work_status, 5, 8)',
    'label define work_status_label 1 "Employed" 2 "Unemployed" 3 "Other"',
    'label values simple_work_status work_status_label',
    'xtile income_quintile = conrinc, nq(5)',
    'gen income_category = 3 if income_quintile == 5',
    'replace income_category = 2 if inrange(income_quintile, 3, 4)',
    'replace income_category = 1 if inrange(income_quintile, 1, 2)',
    'gen stability_score = 0',
    'replace stability_score = stability_score + income_quintile - 1',
    'replace stability_score = stability_score + 2 if full_time == 1',
    'save "GSS_2022_manipulated.dta", replace',
    'drop if missing(I_AGE) | missing(PRES20)',
    'egen group_total = total(1), by(I_AGE)',
    'egen total_biden = total(PRES20 == 1), by(I_AGE)',
    'egen total_trump = total(PRES20 == 2), by(I_AGE)',
    'egen total_other = total(PRES20 == 3), by(I_AGE)',
    'egen total_did_not_vote = total(PRES20 == 4), by(I_AGE)',
    'gen pct_biden = 100 * total_biden / group_total',
    'gen pct_trump = 100 * total_trump / group_total',
    'gen pct_other = 100 * total_other / group_total',
    'gen pct_did_not_vote = 100 * total_did_not_vote / group_total',
    'collapse (mean) pct_biden pct_trump pct_other pct_did_not_vote, by(I_AGE)',
    'sort I_AGE',
    'save "processed_voting_preferences.dta", replace',
    'use "municipalities.dta", clear',
    'gen nyears = 22',
    'expand nyears',
    'bysort mun_code: gen year = 2000 + _n',
    'drop nyears',
    'xtset mun_code year',
    'save "mypanel.dta", replace',
    'import delimited "coca_crops_2001-2022.csv", stringcols(5) clear',
    'foreach num of numlist 5/26 {',
    '    rename v`num\' coca`=`num\' + 1996\'',
    '}',
    'destring coca2001-coca2022, replace force',
    'reshape long coca, i(coddepto departamento codmpio municipio) j(year)',
    'rename codmpio mun_code',
    'save "coca_crops_2001-2022_modified.dta", replace',
    'use "mypanel.dta", clear',
    'merge 1:1 mun_code year using "coca_crops_2001-2022_modified.dta", keepusing(coca)',
    'drop _merge',
    'save "mypanel_final.dta", replace'
  ), s2)
  r2 <- run_dodo(s2, workdir = workdir)
  expect_identical(r2$status, 0L, info = r2$output)

  # Independent R oracle for GSS_2022 voting preferences
  gss_raw <- haven::read_dta(gss_dta)
  gss_sub <- gss_raw[!is.na(gss_raw$I_AGE) & !is.na(gss_raw$PRES20), ]
  ages <- sort(unique(as.numeric(gss_sub$I_AGE)))
  vote_got <- haven::read_dta(file.path(workdir, "processed_voting_preferences.dta"))
  expect_equal(as.numeric(vote_got$I_AGE), ages)
  for (i in seq_along(ages)) {
    g <- gss_sub[as.numeric(gss_sub$I_AGE) == ages[i], ]
    expect_equal(as.numeric(vote_got$pct_biden[i]), 100 * mean(as.numeric(g$PRES20) == 1), tolerance = 1e-6)
    expect_equal(as.numeric(vote_got$pct_trump[i]), 100 * mean(as.numeric(g$PRES20) == 2), tolerance = 1e-6)
    expect_equal(as.numeric(vote_got$pct_other[i]), 100 * mean(as.numeric(g$PRES20) == 3), tolerance = 1e-6)
    expect_equal(as.numeric(vote_got$pct_did_not_vote[i]), 100 * mean(as.numeric(g$PRES20) == 4), tolerance = 1e-6)
  }

  # Independent R oracle for municipalities + coca_crops reshape & merge
  mun_raw <- haven::read_dta(mun_dta)
  coca_raw <- read.csv(coca_csv, stringsAsFactors = FALSE, check.names = FALSE)
  panel_got <- haven::read_dta(file.path(workdir, "mypanel_final.dta"))
  expect_identical(nrow(panel_got), nrow(mun_raw) * 22L)
  expect_identical(sort(unique(as.integer(panel_got$year))), 2001L:2022L)
  coca_num <- suppressWarnings(as.numeric(as.matrix(coca_raw[, as.character(2001:2022)])))
  expect_equal(sum(panel_got$coca, na.rm = TRUE), sum(coca_num, na.rm = TRUE), tolerance = 1e-4)
  expect_identical(sum(!is.na(panel_got$coca)), sum(!is.na(coca_num)))
})

test_that("ipa-stata-trainings Stata 101, Stata 201 (reverse program & Olympics), and Randomization match R oracles", {
  root <- repo_root()
  ipa <- file.path(root, "corpus", "projects", "ipa-stata-trainings", "files")
  intro_dta <- file.path(ipa, "Stata 101", "Data", "intro.dta")
  psych_dta <- file.path(ipa, "Stata 201", "Raw", "Psych.dta")
  olympics_dta <- file.path(ipa, "Stata 201", "Raw", "Olympics 1.dta")
  balsakhi_dta <- file.path(ipa, "Randomization", "RandomizationExercise_balsakhi_data.dta")
  skip_if_not(
    file.exists(intro_dta) && file.exists(psych_dta) && file.exists(olympics_dta) && file.exists(balsakhi_dta),
    "ipa-stata-trainings data not present"
  )

  workdir <- tempfile("dodo-ipa-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(intro_dta, file.path(workdir, "intro.dta"))
  file.copy(psych_dta, file.path(workdir, "Psych.dta"))
  file.copy(olympics_dta, file.path(workdir, "Olympics 1.dta"))
  file.copy(balsakhi_dta, file.path(workdir, "balsakhi.dta"))

  # 1. Stata 101 Ch 6 Ex 1 verified against R
  s1 <- file.path(workdir, "ex1.do")
  writeLines(c(
    'clear',
    'set more off',
    'set mem 10m',
    'version 10.0',
    'cap log close',
    'use "intro.dta", clear',
    'gen lowattendance = ( attendance < .60 )',
    'summarize lowattendance if school==1 | school==3, meanonly',
    'display "LOW_13=" %18.10f r(mean)',
    'summarize attendance if female==0 & (school==2 | school==4), meanonly',
    'display "ATT_M24=" %18.10f r(mean)'
  ), s1)
  r1 <- run_dodo(s1, workdir = workdir, quiet = FALSE)
  expect_identical(r1$status, 0L, info = r1$output)
  intro_df <- haven::read_dta(intro_dta)
  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  expect_equal(
    get_val(r1$output, "LOW_13"),
    mean(intro_df$attendance[intro_df$school %in% c(1, 3)] < 0.60, na.rm = TRUE),
    tolerance = 1e-6
  )
  expect_equal(
    get_val(r1$output, "ATT_M24"),
    mean(intro_df$attendance[intro_df$female == 0 & intro_df$school %in% c(2, 4)], na.rm = TRUE),
    tolerance = 1e-6
  )

  # 2. Stata 201 reverse_program_example.do on Psych.dta (extended macro : value label, label list r(max), : label)
  s2 <- file.path(workdir, "test_reverse.do")
  writeLines(c(
    'use "Psych.dta", clear',
    'capture program drop reverse',
    'program define reverse',
    '    syntax varname, GENerate(name)',
    '    local lab : value label `varlist\'',
    '    qui label list `lab\'',
    '    local n = r(max)',
    '    g `generate\' = `n\' - `varlist\'',
    '    forval i = 1/`n\' {',
    '        local num = `n\' - `i\'',
    '        local text : label `lab\' `i\'',
    '        label define revlab `num\' "`text\'", modify',
    '    }',
    '    label values `generate\' revlab',
    'end',
    'reverse scheier1, gen(revscheier)',
    'save "psych_rev.dta", replace'
  ), s2)
  r2 <- run_dodo(s2, workdir = workdir)
  expect_identical(r2$status, 0L, info = r2$output)
  psych_raw <- haven::read_dta(psych_dta)
  psych_out <- haven::read_dta(file.path(workdir, "psych_rev.dta"))
  max_lbl <- max(as.numeric(attr(psych_raw$scheier1, "labels")))
  expect_equal(as.numeric(psych_out$revscheier), max_lbl - as.numeric(psych_raw$scheier1))
  orig_lbls <- attr(psych_raw$scheier1, "labels")
  rev_lbls <- attr(psych_out$revscheier, "labels")
  expect_true(length(rev_lbls) >= 1L)
  expect_identical(names(rev_lbls)[rev_lbls == 0], names(orig_lbls)[orig_lbls == max_lbl])

  # 3. Stata 201 Olympics 1.dta (reshape - answers.do example 1: bysort country (year) lag check across 46 sports)
  s3 <- file.path(workdir, "test_olympics.do")
  writeLines(c(
    'use "Olympics 1.dta", clear',
    'generate sportchange = 0',
    'forvalues i = 1/46 {',
    '    bysort country (year): replace sportchange = 1 if sport`i\' != sport`i\'[_n - 1] & _n > 1',
    '}',
    'save "olympics_out.dta", replace'
  ), s3)
  r3 <- run_dodo(s3, workdir = workdir)
  expect_identical(r3$status, 0L, info = r3$output)
  oly_raw <- haven::read_dta(olympics_dta)
  oly_raw <- oly_raw[order(oly_raw$country, oly_raw$year), ]
  expected_change <- integer(nrow(oly_raw))
  for (i in 1:46) {
    v <- as.numeric(oly_raw[[paste0("sport", i)]])
    same_c <- c(FALSE, oly_raw$country[-1] == oly_raw$country[-nrow(oly_raw)])
    diff_v <- c(FALSE, (is.na(v[-1]) != is.na(v[-length(v)])) | (!is.na(v[-1]) & !is.na(v[-length(v)]) & v[-1] != v[-length(v)]))
    expected_change[same_c & diff_v] <- 1L
  }
  oly_out <- haven::read_dta(file.path(workdir, "olympics_out.dta"))
  oly_out <- oly_out[order(oly_out$country, oly_out$year), ]
  expect_equal(as.integer(oly_out$sportchange), expected_change)

  # 4. RandomizationExercise.do stratified randomization on balsakhi data
  s4 <- file.path(workdir, "test_rand.do")
  writeLines(c(
    'use "balsakhi.dta", clear',
    'set seed 20140402',
    'isid schoolid',
    'sort schoolid',
    'generate random = runiform()',
    'bysort language school_type: generate strata_size = _N',
    'bysort language school_type (random): generate strata_index = _n',
    'generate treatment = strata_index <= strata_size / 2',
    'save "balsakhi_rand.dta", replace'
  ), s4)
  r4 <- run_dodo(s4, workdir = workdir)
  expect_identical(r4$status, 0L, info = r4$output)
  bal_raw <- haven::read_dta(balsakhi_dta)
  bal_out <- haven::read_dta(file.path(workdir, "balsakhi_rand.dta"))
  expect_identical(nrow(bal_out), nrow(bal_raw))
  strata_tab <- table(bal_out$language, bal_out$school_type)
  treat_tab <- tapply(bal_out$treatment, list(bal_out$language, bal_out$school_type), sum)
  treat_tab[is.na(treat_tab)] <- 0
  expect_equal(as.numeric(treat_tab), floor(as.numeric(strata_tab) / 2))
})

test_that("modi-promises-replication income_panel.dta data prep matches R oracle", {
  root <- repo_root()
  panel_dta <- file.path(root, "corpus", "projects", "modi-promises-replication", "files", "data", "income_panel.dta")
  skip_if_not(file.exists(panel_dta), "income_panel.dta not present")

  workdir <- tempfile("dodo-modi-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(panel_dta, file.path(workdir, "income_panel.dta"))

  s <- file.path(workdir, "check_panel.do")
  writeLines(c(
    'clear all',
    'global donors "CHN IDN BRA BGD PAK MEX VNM PHL THA TUR EGY KOR ETH ZAF ARG MMR COD POL"',
    'program define load18',
    '    args endyr',
    '    use "income_panel.dta", clear',
    '    gen byte keepme = iso3code == "IND"',
    '    foreach c of global donors {',
    '        replace keepme = 1 if iso3code == "`c\'"',
    '    }',
    '    keep if keepme & year >= 1984 & year <= `endyr\'',
    '    egen id = group(iso3code)',
    '    tsset id year',
    'end',
    'load18 2023',
    'assert r(tmin) == 1984',
    'assert r(tmax) == 2023',
    'quietly levelsof id if iso3code == "IND", local(tr)',
    'assert r(r) == 1',
    'format rgdppc %8.1f',
    'save "modi_filtered.dta", replace'
  ), s)
  res <- run_dodo(s, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  # Independent R oracle on income_panel.dta
  donors <- c("IND", "CHN", "IDN", "BRA", "BGD", "PAK", "MEX", "VNM", "PHL", "THA", "TUR", "EGY", "KOR", "ETH", "ZAF", "ARG", "MMR", "COD", "POL")
  raw <- haven::read_dta(panel_dta)
  ref <- raw[raw$iso3code %in% donors & raw$year >= 1984 & raw$year <= 2023, ]
  got <- haven::read_dta(file.path(workdir, "modi_filtered.dta"))
  expect_identical(nrow(got), nrow(ref))
  expect_identical(length(unique(got$iso3code)), 19L)
  expect_equal(
    mean(got$rgdppc[got$iso3code == "IND"], na.rm = TRUE),
    mean(ref$rgdppc[ref$iso3code == "IND"], na.rm = TRUE),
    tolerance = 1e-6
  )
})

test_that("beio-tmle nhefs.dta OLS (HC1) and logit match independent R lm() and glm() oracles", {
  root <- repo_root()
  nhefs_dta <- file.path(root, "corpus", "projects", "beio-tmle", "files", "nhefs.dta")
  skip_if_not(file.exists(nhefs_dta), "nhefs.dta not present")

  workdir <- tempfile("dodo-nhefs-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(nhefs_dta, file.path(workdir, "nhefs.dta"))

  s <- file.path(workdir, "nhefs_check.do")
  writeLines(c(
    'version 15.1',
    'clear all',
    'set more off',
    'local gain_kg 10',
    'use "nhefs.dta", clear',
    'assert _N == 1566',
    'local A qsmk',
    'local W sex race age school smokeintensity smokeyrs exercise active wt71',
    'gen byte gain10 = wt82_71 >= `gain_kg\' if !missing(wt82_71)',
    'label variable gain10 "Weight gain >= `gain_kg\' kg"',
    'tabstat wt82_71, by(`A\') statistics(n mean sd) format(%9.3f)',
    'tabulate `A\' gain10, row nokey',
    'regress wt82_71 `A\' `W\', vce(robust)',
    'assert e(N) == 1566',
    'display "OLS_B_QSMK=" %18.10f _b[qsmk]',
    'display "OLS_SE_QSMK=" %18.10f _se[qsmk]',
    'logit gain10 `A\' `W\'',
    'assert e(converged) == 1',
    'display "LOGIT_B_QSMK=" %18.10f _b[qsmk]',
    'display "LOGIT_SE_QSMK=" %18.10f _se[qsmk]'
  ), s)
  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Independent R lm() + HC1 and glm(binomial) oracles on nhefs.dta
  df <- as.data.frame(haven::read_dta(nhefs_dta))
  df$gain10 <- as.integer(df$wt82_71 >= 10)
  fit_ols <- lm(wt82_71 ~ qsmk + sex + race + age + school + smokeintensity + smokeyrs + exercise + active + wt71, data = df)
  X <- model.matrix(fit_ols)
  u <- residuals(fit_ols)
  bread <- solve(crossprod(X))
  hc1_se <- sqrt(diag((nrow(X) / (nrow(X) - ncol(X))) * (bread %*% crossprod(X * u) %*% bread)))
  fit_logit <- glm(gain10 ~ qsmk + sex + race + age + school + smokeintensity + smokeyrs + exercise + active + wt71, data = df, family = binomial())

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  expect_equal(get_val(res$output, "OLS_B_QSMK"), unname(coef(fit_ols)["qsmk"]), tolerance = 1e-6)
  expect_equal(get_val(res$output, "OLS_SE_QSMK"), unname(hc1_se["qsmk"]), tolerance = 1e-5)
  expect_equal(get_val(res$output, "LOGIT_B_QSMK"), unname(coef(fit_logit)["qsmk"]), tolerance = 1e-5)
  expect_equal(get_val(res$output, "LOGIT_SE_QSMK"), unname(summary(fit_logit)$coefficients["qsmk", "Std. Error"]), tolerance = 1e-4)
})

test_that("xtreg (fe/re), estat hettest, hausman, and ipa Stata 102 lab/negative-in work", {
  set.seed(7)
  n <- 60
  id <- rep(1:10, each = 6)
  t <- rep(1:6, times = 10)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  u <- rep(rnorm(10, sd = 2), each = 6)
  y <- 1 + 2 * x1 - 1.5 * x2 + u + rnorm(n, sd = 0.5)
  df <- data.frame(id = id, t = t, y = y, x1 = x1, x2 = x2)

  res <- run_do_string(c(
    'use "input.dta", clear',
    'regress y x1 x2',
    'estat hettest',
    'assert r(df) == 1',
    'assert r(chi2) >= 0',
    'assert r(p) >= 0 & r(p) <= 1',
    'xtset id t',
    'xtreg y x1 x2, fe',
    'estimates store fe_m',
    'xtreg y x1 x2, re',
    'estimates store re_m',
    'hausman fe_m re_m',
    'assert r(df) == 2',
    'assert r(chi2) >= 0',
    'lab var y "Outcome Y"',
    'keep in -10/-1',
    'assert _N == 10',
    'save "out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)
  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(nrow(out), 10L)
  expect_identical(attr(out$y, "label", exact = TRUE), "Outcome Y")
})
