test_that("intro-stata-econ auto.dta exploration and GSS_2022.dta manipulation + xtile work", {
  root <- repo_root()
  tut_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  auto_dta <- file.path(tut_dir, "auto.dta")
  gss_dta <- file.path(tut_dir, "GSS_2022.dta")
  skip_if_not(file.exists(auto_dta), "auto.dta not present")
  skip_if_not(file.exists(gss_dta), "GSS_2022.dta not present")

  workdir <- tempfile("dodo-intro-econ-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto_dta, file.path(workdir, "auto.dta"))
  file.copy(gss_dta, file.path(workdir, "GSS_2022.dta"))

  # Part 1: auto.dta exploration (mirrors 1. Data Exploration.do core Stata commands)
  s1 <- file.path(workdir, "part1.do")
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
    'assert _N == 74'
  ), s1)
  r1 <- run_dodo(s1, workdir = workdir, extra_args = c("--allow-gui-noop"))
  expect_identical(r1$status, 0L, info = r1$output)

  # Part 2: GSS_2022.dta manipulation + xtile (mirrors 2. Data Manipulation and Graphing Techniques.do)
  s2 <- file.path(workdir, "part2.do")
  writeLines(c(
    'clear all',
    'use "GSS_2022.dta", clear',
    'describe',
    'rename wrkstat work_status',
    'gen high_education = educ >= 16',
    'gen conrinc_log = log(conrinc) if conrinc > 0',
    'gen full_time = (work_status == 1)',
    'gen simple_work_status = .',
    'replace simple_work_status = 1 if inrange(work_status, 1, 3)',
    'replace simple_work_status = 2 if work_status == 4',
    'replace simple_work_status = 3 if inrange(work_status, 5, 8)',
    'label define work_status_label 1 "Employed" 2 "Unemployed" 3 "Other"',
    'label values simple_work_status work_status_label',
    'tabulate simple_work_status',
    'xtile income_quintile = conrinc, nq(5)',
    'tabulate income_quintile',
    'save "gss_out.dta", replace'
  ), s2)
  r2 <- run_dodo(s2, workdir = workdir)
  expect_identical(r2$status, 0L, info = r2$output)

  gss_out <- haven::read_dta(file.path(workdir, "gss_out.dta"))
  expect_true("income_quintile" %in% names(gss_out))
  q_vals <- sort(unique(na.omit(as.numeric(gss_out$income_quintile))))
  expect_identical(q_vals, c(1, 2, 3, 4, 5))
})

test_that("ipa-stata-trainings Stata 101 Sample Do-file Ch 6 Ex 1 workflow runs on intro.dta", {
  root <- repo_root()
  intro_dta <- file.path(root, "corpus", "projects", "ipa-stata-trainings", "files", "Stata 101", "Data", "intro.dta")
  skip_if_not(file.exists(intro_dta), "intro.dta not present")

  workdir <- tempfile("dodo-ipa-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(intro_dta, file.path(workdir, "intro.dta"))

  s <- file.path(workdir, "ex1.do")
  writeLines(c(
    'clear',
    'set more off',
    'set mem 10m',
    'version 10.0',
    'cap log close',
    'use "intro.dta", clear',
    'summ attendance',
    'tab attendance',
    'gen lowattendance = ( attendance < .60 )',
    'summ lowattendance',
    'summ lowattendance if school==1 | school==3',
    'summ lowattendance if school==2 | school==4',
    'summ attendance if female==0 & (school==2 | school==4)'
  ), s)
  res <- run_dodo(s, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("modi-promises-replication income_panel.dta data loading, tsset, levelsof, and single-line if work", {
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
    'local ok_cnt = 0',
    'foreach c in IND $donors {',
    '    quietly count if iso3code == "`c\'"',
    '    local n = r(N)',
    '    if `n\' > 0 local ok_cnt = `ok_cnt\' + 1',
    '    else display as error "`c\': missing"',
    '}',
    'assert `ok_cnt\' == 19'
  ), s)
  res <- run_dodo(s, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("beio-tmle nhefs.dta descriptive and regression workflow runs end-to-end", {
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
    'logit gain10 `A\' `W\'',
    'assert e(converged) == 1'
  ), s)
  res <- run_dodo(s, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)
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
