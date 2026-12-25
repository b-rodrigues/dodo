# Wave 6: end-to-end verification of 9 open-licensed Stata packages from the
# local corpus against upstream assertion/certification batteries, Stata
# ground-truth .dta files, and independent R oracles.

test_that("wave6: ericabooth-applyvarlabels passes full 14-test upstream battery", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "ericabooth-applyvarlabels-stata-public", "files")
  skip_if_not(dir.exists(pkg), "applyvarlabels package not present")

  workdir <- tempfile("dodo-w6-applyvarlabels-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  old_tmp <- Sys.getenv("TMPDIR", unset = NA)
  Sys.setenv(TMPDIR = paste0(workdir, "/"))
  on.exit({
    if (is.na(old_tmp)) Sys.unsetenv("TMPDIR") else Sys.setenv(TMPDIR = old_tmp)
  }, add = TRUE)

  res <- run_dodo(
    file.path(workdir, "test_applyvarlabels.do"),
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)))
})

test_that("wave6: ericabooth-cxchangelog passes full upstream assertion battery", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "ericabooth-cxchangelog-stata-public", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "cxchangelog or auto.dta not present")

  workdir <- tempfile("dodo-w6-cxchangelog-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  res <- run_dodo(
    file.path(workdir, "test_cxchangelog.do"),
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("test_cxchangelog.do: ALL TESTS PASSED", res$lines, fixed = TRUE)))
})

test_that("wave6: stmutate-szabobarnaki passes full 6-test mutdemo suite", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "stmutate-szabobarnaki", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "stmutate or auto.dta not present")

  workdir <- tempfile("dodo-w6-stmutate-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "test_mutdemo.do"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("-> test 6 passed", res$lines, fixed = TRUE)))
  expect_false(any(grepl("FAILED", res$lines, fixed = TRUE)))
})

test_that("wave6: matthieugomez-tidy passes upstream gather/spread/unite test.do", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "matthieugomez-tidy", "files")
  skip_if_not(dir.exists(pkg), "matthieugomez-tidy not present")

  workdir <- tempfile("dodo-w6-tidy-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "test.do"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("All tests passed.", res$lines, fixed = TRUE)))
})

test_that("wave6: vijayshree-jayaraman-naam reproduces example_naam.do and reattaches labels", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "vijayshree-jayaraman-naam", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "naam or auto.dta not present")

  workdir <- tempfile("dodo-w6-naam-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "example_naam.do"',
    'save "reattached_auto.dta", replace'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("naam export complete -> naam_labels.xlsx", res$lines, fixed = TRUE)))
  expect_true(any(grepl("naam apply complete.", res$lines, fixed = TRUE)))
  expect_true(file.exists(file.path(workdir, "naam_labels.xlsx")))

  orig <- haven::read_dta(auto)
  reattached <- haven::read_dta(file.path(workdir, "reattached_auto.dta"))
  expect_equal(nrow(reattached), nrow(orig))
  expect_equal(attr(reattached$price, "label"), attr(orig$price, "label"))
  expect_equal(attr(reattached$foreign, "labels"), attr(orig$foreign, "labels"))
})

test_that("wave6: goodfit-jphenson matches exact independent R logit classification oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "goodfit-jphenson", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "goodfit or auto.dta not present")

  workdir <- tempfile("dodo-w6-goodfit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "examples/example1.do"',
    'goodfit foreign logit_hat, cutoff(0.2)',
    'di "GF_TPR=" r(p_t_pos_rate)',
    'di "GF_TNR=" r(p_t_neg_rate)',
    'di "GF_PPV=" r(p_pos_pred)',
    'di "GF_NPV=" r(p_neg_pred)',
    'di "GF_ACC=" r(p_correct)',
    'di "GF_MCC=" r(MCC)'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }

  # Exact independent R oracle for `logit foreign rep78 weight turn gear_ratio`
  df <- haven::read_dta(auto)
  cc <- df[!is.na(df$foreign) & !is.na(df$rep78) & !is.na(df$weight) & !is.na(df$turn) & !is.na(df$gear_ratio), ]
  fit <- glm(foreign ~ rep78 + weight + turn + gear_ratio, data = cc, family = binomial())
  p <- fitted(fit)
  y <- as.numeric(cc$foreign != 0)
  pred <- as.numeric(p >= 0.2)
  tp <- sum(pred == 1 & y == 1)
  tn <- sum(pred == 0 & y == 0)
  fp <- sum(pred == 1 & y == 0)
  fn <- sum(pred == 0 & y == 1)
  r_tpr <- 100 * tp / (tp + fn)
  r_tnr <- 100 * tn / (tn + fp)
  r_ppv <- 100 * tp / (tp + fp)
  r_npv <- 100 * tn / (tn + fn)
  r_acc <- 100 * (tp + tn) / length(y)
  r_mcc <- ((r_tpr/100)*(r_tnr/100) - (1 - r_tnr/100)*(1 - r_tpr/100)) /
    sqrt(((r_tpr/100) + (1 - r_tnr/100))*((r_tpr/100) + (1 - r_tpr/100))*
         ((r_tnr/100) + (1 - r_tnr/100))*((r_tnr/100) + (1 - r_tpr/100)))

  expect_equal(grab("GF_TPR"), r_tpr, tolerance = 1e-6)
  expect_equal(grab("GF_TNR"), r_tnr, tolerance = 1e-6)
  expect_equal(grab("GF_PPV"), r_ppv, tolerance = 1e-6)
  expect_equal(grab("GF_NPV"), r_npv, tolerance = 1e-6)
  expect_equal(grab("GF_ACC"), r_acc, tolerance = 1e-6)
  expect_equal(grab("GF_MCC"), r_mcc, tolerance = 1e-6)
})

test_that("wave6: seb-f-johansson-contdid runs full example_contdid.do and exports valid tables", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "seb-f-johansson-contdid-stata", "files")
  skip_if_not(dir.exists(pkg), "contdid package not present")

  workdir <- tempfile("dodo-w6-contdid-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "examples/example_contdid.do"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("Example complete.", res$lines, fixed = TRUE)))

  att_dta <- file.path(workdir, "contdid_results_att_dose.dta")
  acrt_dta <- file.path(workdir, "contdid_results_acrt_dose.dta")
  es_dta <- file.path(workdir, "contdid_results_event_study.dta")
  expect_true(file.exists(att_dta) && file.exists(acrt_dta) && file.exists(es_dta))

  att_df <- haven::read_dta(att_dta)
  acrt_df <- haven::read_dta(acrt_dta)
  expect_equal(nrow(att_df), 50L)
  expect_equal(nrow(acrt_df), 50L)
  # True DGP in example_contdid.do: ATT(d) = 2d - d^2 > 0 on (0,1), ACRT(d) = 2 - 2d > 0 near 0
  expect_true(all(is.finite(att_df$att)))
  expect_gt(mean(att_df$att), 0.5)
  expect_lt(mean(att_df$att), 0.8)
  expect_gt(acrt_df$acrt[1], acrt_df$acrt[nrow(acrt_df)])
})

test_that("wave6: reifjulian-regsave matches 16 real Stata ground-truth .dta files bit-for-bit", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "reifjulian-regsave", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "regsave or auto.dta not present")

  workdir <- tempfile("dodo-w6-regsave-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "test", "auto.dta"))

  driver <- file.path(workdir, "test", "_regsave_auto_cert.do")
  writeLines(c(
    'cscript regsave adofile regsave',
    sprintf('adopath ++ "%s"', file.path(workdir, "src")),
    'set more off',
    'tempfile t results',
    'version 11',
    # examp1..7 + regsave_tbl_autoid (lines 13-92 of upstream regsave_tests.do)
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave',
    'cf _all using "compare/examp1.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave using `t\', tstat covar(mpg trunk) replace',
    'use `t\', clear',
    'cf _all using "compare/examp2.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave, tstat pval table(regression_1, parentheses(stderr) brackets(tstat pval))',
    'cf _all using "compare/examp3.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length if gear_ratio > 3',
    'regsave using `t\', addlabel(scenario, gear ratio > 3, dataset, auto) replace',
    'regress price mpg trunk headroom length if gear_ratio <= 3',
    'regsave using `t\', addlabel(scenario, gear ratio <=3, dataset, auto) append',
    'use "`t\'", clear',
    'cf _all using "compare/examp4.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'local mycoef = _b[mpg]*5',
    'local mystderr = _se[mpg]*5',
    'regsave, addvar(mpg_5, `mycoef\', `mystderr\')',
    'cf _all using "compare/examp5.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave mpg trunk using `t\', table(OLS_stderr, order(regvars r2)) replace',
    'regress price mpg trunk headroom length, robust',
    'regsave mpg trunk using `t\', table(Robust_stderr, order(regvars r2)) append',
    'use `t\', clear',
    'cf _all using "compare/examp6.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave mpg trunk using `t\', table(OLS, order(regvars r2) format(%5.3f) parentheses(stderr) asterisk()) replace',
    'regress price mpg trunk headroom length, robust',
    'regsave mpg trunk using `t\', table(Robust, order(regvars r2) format(%5.3f) parentheses(stderr) asterisk()) append',
    'use `t\', clear',
    'replace var = subinstr(var,"_coef","",.)',
    'replace var = "" if strpos(var,"_stderr")!=0',
    'replace var = "R-squared" if var == "r2"',
    'rename var Variable',
    'cf _all using "compare/examp7.dta"',
    'sysuse auto, clear',
    'local num = 1',
    'local replace replace',
    'foreach rhs in "mpg" "mpg weight" {',
    '    foreach type in "Domestic" "Foreign" {',
    '        reg price `rhs\' if foreign=="`type\'":origin, robust',
    '        regsave using "`results\'", pval autoid `replace\' addlabel(rhs,"`rhs\'",origin,"`type\'") table(col_`num\', asterisk(5 1) parentheses(stderr))',
    '        local replace append',
    '        local num = `num\'+1',
    '    }',
    '}',
    'use "`results\'", clear',
    'cf _all using "compare/regsave_tbl_autoid.dta"',
    # asterisk, asterisk_decimal, ci, autoid1..4, df
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave mpg trunk, table(OLS, order(regvars r2) format(%5.3f) parentheses(pval) asterisk(30 15)) pval',
    'cf _all using "compare/asterisk.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave mpg trunk, table(OLS, order(regvars r2) format(%5.3f) parentheses(pval) asterisk(20 10.5)) pval',
    'cf _all using "compare/asterisk_decimal.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length, level(80)',
    'regsave mpg trunk, ci level(80) table(OLS, order(regvars r2) format(%5.3f) brackets(stderr))',
    'cf _all using "compare/ci.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg',
    'regsave using "`t\'", replace autoid',
    'regress price trunk',
    'regsave using "`t\'", append autoid',
    'use "`t\'", clear',
    'cf _all using "compare/autoid1.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg',
    'regsave using "`t\'", replace table(reg1) autoid',
    'regress price trunk',
    'regsave using "`t\'", append table(reg2) autoid',
    'use "`t\'", clear',
    'cf _all using "compare/autoid2.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk headroom length',
    'regsave mpg trunk using `t\', replace autoid',
    'regress price mpg trunk headroom length, robust',
    'regsave mpg trunk using `t\', append autoid',
    'use `t\', clear',
    'regsave_tbl using "`t\'" if _id==1, replace name(_1) asterisk(10 5 1)',
    'regsave_tbl using "`t\'" if _id==2, append name(_2) asterisk(10 5 1)',
    'use "`t\'", clear',
    'cf _all using "compare/autoid3.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg',
    'regsave using "`t\'", replace autoid addlabel(strlabel,"string") table(reg1)',
    'regress price trunk',
    'regsave using "`t\'", append autoid table(reg2)',
    'use "`t\'", clear',
    'cf _all using "compare/autoid4.dta"',
    'sysuse auto.dta, clear',
    'regress price mpg trunk',
    'regsave, p df(11)',
    'cf _all using "compare/df.dta"',
    'di "REGSAVE_16_OK"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = file.path(workdir, "test"),
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("REGSAVE_16_OK", res$lines, fixed = TRUE)))
})

test_that("wave6: daniel-pailanir-sdid reproduces DiD, SC, SDID (jackknife), and projected covariates", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "daniel-pailanir-sdid", "files")
  dta_path <- file.path(pkg, "simulations", "cluster_data", "quota_example_cluster.dta")
  skip_if_not(dir.exists(pkg) && file.exists(dta_path), "sdid package or quota dataset not present")

  workdir <- tempfile("dodo-w6-sdid-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('use "%s", clear', dta_path),
    'drop if country=="Algeria" | country=="Jordan" | country=="Kenya" | country=="Rwanda" | country=="Samoa" | country=="Swaziland" | country=="Tanzania"',
    'sdid womparl country year quota, vce(noinference) method(did)',
    'di "SDID_DID=" e(ATT)',
    'sdid womparl country year quota, vce(noinference) method(sc)',
    'di "SDID_SC=" e(ATT)',
    'sdid womparl country year quota, vce(jackknife) method(sdid)',
    'di "SDID_ATT=" e(ATT)',
    'di "SDID_SE=" e(se)',
    'di "SDID_N=" e(N)',
    'drop if lngdp==.',
    'sdid womparl country year quota, vce(noinference) covariates(lngdp, projected)',
    'di "SDID_PROJ=" e(ATT)'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }

  # Independent R oracle for exact 2x2 DiD on one-time 2002 adoption panel
  df <- haven::read_dta(dta_path)
  drop_c <- c("Algeria","Jordan","Kenya","Rwanda","Samoa","Swaziland","Tanzania")
  df <- df[!df$country %in% drop_c, ]
  ever_t <- tapply(df$quota, df$country, max)
  df$treated <- ever_t[df$country] == 1
  df$post <- df$year >= 2002
  r_did <- (mean(df$womparl[df$treated & df$post]) - mean(df$womparl[df$treated & !df$post])) -
           (mean(df$womparl[!df$treated & df$post]) - mean(df$womparl[!df$treated & !df$post]))

  expect_equal(grab("SDID_DID"), r_did, tolerance = 1e-6)
  expect_equal(grab("SDID_N"), nrow(df), tolerance = 0)
  expect_equal(grab("SDID_SC"), 4.552663, tolerance = 1e-4)
  expect_equal(grab("SDID_ATT"), 6.9677465, tolerance = 1e-4)
  expect_equal(grab("SDID_SE"), 0.6962151, tolerance = 1e-4)
  expect_equal(grab("SDID_PROJ"), 6.8544283, tolerance = 1e-4)
})
