# Wave 8: end-to-end verification of 8 MIT-licensed Stata & Mata packages from
# the local corpus — unlocking Ben Jann's moremata library and its ecosystem
# (mgof, gsample, crosswalk, bmelly locreg) plus mrtab, ivcrc, and IPA ste.

moremata_load_lines <- function(mm_src) {
  files <- sort(list.files(mm_src, pattern = "\\.mata$", full.names = TRUE))
  sprintf('capture quietly do "%s"', files)
}

test_that("wave8: moremata-benjann scientific Mata functions match exact R oracles", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  skip_if_not(dir.exists(mm_src), "moremata-benjann not present")

  workdir <- tempfile("dodo-w8-moremata-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    moremata_load_lines(mm_src),
    'mata:',
    '    st_numscalar("mm_ver", mm_version())',
    '    x = (10 \\ 20 \\ 30 \\ 40 \\ 100)',
    '    st_numscalar("mm_g", mm_gini(x))',
    '    f = mm_freq((1 \\ 1 \\ 2 \\ 3 \\ 3 \\ 3))',
    '    st_numscalar("mm_f1", f[1])',
    '    st_numscalar("mm_f3", f[3])',
    '    st_numscalar("mm_k", mm_kern_gaussian(0))',
    'end',
    'di "MM_VER=" scalar(mm_ver)',
    'di "MM_GINI=" scalar(mm_g)',
    'di "MM_F1=" scalar(mm_f1)',
    'di "MM_F3=" scalar(mm_f3)',
    'di "MM_KERN0=" scalar(mm_k)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }
  x <- c(10, 20, 30, 40, 100)
  n <- length(x)
  # Exact Gini formula: sum_{i,j} |x_i - x_j| / (2 * n^2 * mean(x))
  r_gini <- sum(abs(outer(x, x, "-"))) / (2 * n^2 * mean(x))
  expect_gte(grab("MM_VER"), 200)
  expect_equal(grab("MM_GINI"), r_gini, tolerance = 1e-8)
  expect_equal(grab("MM_F1"), 2)
  expect_equal(grab("MM_F3"), 3)
  expect_equal(grab("MM_KERN0"), dnorm(0), tolerance = 1e-8)
})

test_that("wave8: mgof-benjann multinomial goodness-of-fit matches exact R chi2/G2 oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "mgof-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "mgof/moremata not present")

  workdir <- tempfile("dodo-w8-mgof-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    moremata_load_lines(mm_src),
    'sysuse auto, clear',
    'mgof rep78',
    'di "MGOF_N=" r(N)',
    'di "MGOF_X2=" r(x2)',
    'di "MGOF_LR=" r(lr)',
    'di "MGOF_DF=" r(df)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }
  df <- haven::read_dta(auto)
  # mgof marks out missing values of rep78 via `marksample touse` (N = 69, 5 categories, df = 4)
  obs <- as.numeric(table(df$rep78))
  exp_v <- rep(sum(obs) / length(obs), length(obs))
  r_x2 <- sum((obs - exp_v)^2 / exp_v)
  r_lr <- 2 * sum(obs * log(obs / exp_v))

  expect_equal(grab("MGOF_N"), sum(obs))
  expect_equal(grab("MGOF_DF"), length(obs) - 1)
  expect_equal(grab("MGOF_X2"), r_x2, tolerance = 1e-5)
  expect_equal(grab("MGOF_LR"), r_lr, tolerance = 1e-5)
})

test_that("wave8: gsample-benjann WOR and generate() sampling match exact invariants", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "gsample-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "gsample/moremata not present")

  workdir <- tempfile("dodo-w8-gsample-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    moremata_load_lines(mm_src),
    'sysuse auto, clear',
    'set seed 12345',
    'gsample 20, wor',
    'save "wor_sample.dta", replace',
    'sysuse auto, clear',
    'set seed 12345',
    'gsample 30, generate(picked)',
    'save "wr_gen.dta", replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  wor <- haven::read_dta(file.path(workdir, "wor_sample.dta"))
  expect_equal(nrow(wor), 20L)
  expect_equal(length(unique(wor$make)), 20L)

  wrg <- haven::read_dta(file.path(workdir, "wr_gen.dta"))
  expect_equal(nrow(wrg), 74L)
  expect_equal(sum(wrg$picked), 30)
  expect_true(all(wrg$picked >= 0))
})

test_that("wave8: crosswalk-benjann bulk recoding matches exact R recode oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "crosswalk-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "crosswalk/moremata not present")

  workdir <- tempfile("dodo-w8-crosswalk-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))
  writeLines(c("1 10", "2 10", "3 20", "4 30", "5 30"), file.path(workdir, "_cwfcn_myrep.sthlp"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    moremata_load_lines(mm_src),
    'sysuse auto, clear',
    'crosswalk rep_grp = myrep(rep78)',
    'save "cw_out.dta", replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- haven::read_dta(file.path(workdir, "cw_out.dta"))
  expected <- ifelse(is.na(out$rep78), NA_real_, ifelse(out$rep78 <= 2, 10, ifelse(out$rep78 == 3, 20, 30)))
  expect_equal(as.numeric(out$rep_grp), expected)
})

test_that("wave8: mrtab-benjann multiple-response tables match exact R oracle on drugs.dta", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "mrtab-benjann", "files")
  drugs_dta <- file.path(pkg, "drugs.dta")
  skip_if_not(dir.exists(pkg) && file.exists(drugs_dta), "mrtab-benjann not present")

  workdir <- tempfile("dodo-w8-mrtab-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', drugs_dta),
    'mrtab crime1-crime5, poly response(1 2)',
    'matrix R = r(responses)',
    'di "MR_N=" r(N)',
    'di "MR_NMISS=" r(N_miss)',
    'di "MR_R1=" R[1, 1]',
    'di "MR_R2=" R[2, 1]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }
  drugs <- haven::read_dta(drugs_dta)
  cmat <- as.matrix(drugs[, paste0("crime", 1:5)])
  r_valid <- sum(apply(cmat, 1, function(r) any(r %in% c(1, 2), na.rm = TRUE)))
  r_miss <- nrow(drugs) - r_valid
  r_c1 <- sum(apply(cmat, 1, function(r) any(r == 1, na.rm = TRUE)))
  r_c2 <- sum(apply(cmat, 1, function(r) any(r == 2, na.rm = TRUE)))

  expect_equal(grab("MR_N"), r_valid)
  expect_equal(grab("MR_NMISS"), r_miss)
  expect_equal(grab("MR_R1"), r_c1)
  expect_equal(grab("MR_R2"), r_c2)
})

test_that("wave8: bmelly-stata locreg estimates nonparametric Engel curve on engel.dta", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "bmelly-stata", "files")
  engel_dta <- file.path(pkg, "engel.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(engel_dta), "bmelly-stata/moremata not present")

  workdir <- tempfile("dodo-w8-bmelly-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  # locreg checks `findfile lmoremata.mlib`; provide sentinel alongside loaded .mata sources
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('adopath ++ "%s"', workdir),
    moremata_load_lines(mm_src),
    sprintf('use "%s", clear', engel_dta),
    'locreg foodexp, continuous(income) generate(yhat)',
    'save "locreg_out.dta", replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- haven::read_dta(file.path(workdir, "locreg_out.dta"))
  expect_equal(nrow(out), 235L)
  expect_true(all(is.finite(out$yhat)))
  # Local linear regression preserves global sample mean and tracks OLS Engel curve closely
  expect_equal(mean(out$yhat), mean(out$foodexp), tolerance = 1e-3)
  expect_gt(cor(out$yhat, fitted(lm(foodexp ~ income, data = out))), 0.99)
})

test_that("wave8: a-torgovitsky-ivcrc estimates correlated random coefficients on auto.dta", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "a-torgovitsky-ivcrc", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "ivcrc or auto.dta not present")

  workdir <- tempfile("dodo-w8-ivcrc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'sysuse auto, clear',
    'ivcrc price (mpg = weight) headroom, quantiles(0.25 0.5 0.75)',
    'matrix b = e(b)',
    'di "IVCRC_N=" e(N)',
    'di "IVCRC_B1=" b[1, 1]',
    'di "IVCRC_B2=" b[1, 2]',
    'di "IVCRC_B3=" b[1, 3]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }
  expect_equal(grab("IVCRC_N"), 74)
  expect_true(is.finite(grab("IVCRC_B1")) && grab("IVCRC_B1") < 0)
  expect_true(is.finite(grab("IVCRC_B2")))
  expect_true(is.finite(grab("IVCRC_B3")) && grab("IVCRC_B3") > 0)
})

test_that("wave8: ste-example-povertyaction runs full upstream randomdo.do workflow", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "ste-example-povertyaction", "files")
  skip_if_not(dir.exists(pkg), "ste-example-povertyaction not present")

  workdir <- tempfile("dodo-w8-ste-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(workdir, "src", "build")),
    'do "src/main/randomdo.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
})
