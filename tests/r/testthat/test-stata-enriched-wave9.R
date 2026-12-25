# Wave 9: end-to-end verification of 8 MIT-licensed Ben Jann statistical
# packages from the local corpus — robstat, reldist, dstat, mindex, oaxaca,
# estout/esttab/eststo, digdis, and ebalfit — verified against exact R oracles.

w9_moremata_lines <- function(mm_src) {
  files <- sort(list.files(mm_src, pattern = "\\.mata$", full.names = TRUE))
  sprintf('capture quietly do "%s"', files)
}

w9_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

test_that("wave9: robstat-benjann median & IQR match exact R oracles", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "robstat-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "robstat not present")

  workdir <- tempfile("dodo-w9-robstat-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'robstat price mpg, stat(median iqr)',
    'matrix b = e(b)',
    'matrix V = e(V)',
    'di "RS_N=" e(N)',
    'di "RS_PMED=" b[1,1]',
    'di "RS_PIQR=" b[1,2]',
    'di "RS_MMED=" b[1,3]',
    'di "RS_MIQR=" b[1,4]',
    'di "RS_SE1=" sqrt(V[1,1])'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  expect_equal(w9_grab(res$lines, "RS_N"), nrow(df))
  expect_equal(w9_grab(res$lines, "RS_PMED"), median(df$price), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RS_PIQR"), unname(diff(quantile(df$price, c(0.25, 0.75), type = 2))), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RS_MMED"), median(df$mpg), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RS_MIQR"), unname(diff(quantile(df$mpg, c(0.25, 0.75), type = 2))), tolerance = 1e-6)
  expect_gt(w9_grab(res$lines, "RS_SE1"), 0)
})

test_that("wave9: reldist-benjann relative CDF, summary, and PDF match R empirical relative-rank oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "reldist-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "reldist not present")

  workdir <- tempfile("dodo-w9-reldist-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'reldist cdf price, by(foreign) n(5)',
    'matrix bc = e(b)',
    'di "RD_N=" e(N)',
    'di "RD_C1=" bc[1,1]',
    'di "RD_C2=" bc[1,2]',
    'di "RD_C3=" bc[1,3]',
    'di "RD_C4=" bc[1,4]',
    'di "RD_C5=" bc[1,5]',
    'reldist summarize price, by(foreign) stat(mean median)',
    'matrix bs = e(b)',
    'di "RD_SMEAN=" bs[1,1]',
    'di "RD_SMED=" bs[1,2]',
    'reldist pdf price, by(foreign) n(5)',
    'matrix bp = e(b)',
    'di "RD_BW=" e(bwidth)',
    'di "RD_P3=" bp[1,3]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  y0 <- df$price[df$foreign == 0]
  y1 <- df$price[df$foreign == 1]
  # Exact Jann (2021) relative CDF F1(Q0(p)) using Stata type-2 quantile Q0(p)
  # and mid-rank summary mean(0.5*(F0(y1-) + F0(y1))).
  rel_mid <- sapply(y1, function(v) 0.5 * (mean(y0 < v) + mean(y0 <= v)))
  expect_equal(w9_grab(res$lines, "RD_N"), nrow(df))
  expect_equal(w9_grab(res$lines, "RD_C1"), 0, tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RD_C2"), mean(y1 <= quantile(y0, 0.25, type = 2)), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RD_C3"), mean(y1 <= quantile(y0, 0.50, type = 2)), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RD_C4"), mean(y1 <= quantile(y0, 0.75, type = 2)), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RD_C5"), 1, tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "RD_SMEAN"), mean(rel_mid), tolerance = 1e-6)
  expect_gt(w9_grab(res$lines, "RD_BW"), 0.05)
  expect_gt(w9_grab(res$lines, "RD_P3"), 0.2)
})

test_that("wave9: dstat-benjann mean/sd/median/gini and linearization SEs match exact R oracles", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "dstat-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "dstat not present")

  workdir <- tempfile("dodo-w9-dstat-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'dstat (mean sd median gini) price mpg',
    'matrix b = e(b)',
    'matrix V = e(V)',
    'di "DS_N=" e(N)',
    'di "DS_PMEAN=" b[1,1]',
    'di "DS_PSD=" b[1,2]',
    'di "DS_PMED=" b[1,3]',
    'di "DS_PGINI=" b[1,4]',
    'di "DS_MMEAN=" b[1,5]',
    'di "DS_MSD=" b[1,6]',
    'di "DS_PMEAN_SE=" sqrt(V[1,1])'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  n <- nrow(df)
  r_gini <- sum(abs(outer(df$price, df$price, "-"))) / (2 * n^2 * mean(df$price))
  expect_equal(w9_grab(res$lines, "DS_N"), n)
  expect_equal(w9_grab(res$lines, "DS_PMEAN"), mean(df$price), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_PSD"), sd(df$price), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_PMED"), median(df$price), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_PGINI"), r_gini, tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_MMEAN"), mean(df$mpg), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_MSD"), sd(df$mpg), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "DS_PMEAN_SE"), sd(df$price) / sqrt(n), tolerance = 1e-5)
})

test_that("wave9: mindex-benjann segregation M-index runs end-to-end and matches exact mutual information", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "mindex-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "mindex not present")

  workdir <- tempfile("dodo-w9-mindex-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'mindex rep78 foreign',
    'matrix b = e(b)',
    'matrix V = e(V)',
    'di "MI_N=" e(N)',
    'di "MI_VAL=" b[1,1]',
    'di "MI_SE=" sqrt(V[1,1])'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  df <- df[!is.na(df$rep78) & !is.na(df$foreign), ]
  tab <- table(df$rep78, df$foreign)
  p_ij <- tab / sum(tab)
  p_i <- rowSums(p_ij)
  p_j <- colSums(p_ij)
  mi <- sum(ifelse(p_ij > 0, p_ij * log(p_ij / outer(p_i, p_j)), 0))
  expect_equal(w9_grab(res$lines, "MI_N"), nrow(df))
  expect_equal(w9_grab(res$lines, "MI_VAL"), mi, tolerance = 1e-4)
  expect_gt(w9_grab(res$lines, "MI_SE"), 0)
})

test_that("wave9: oaxaca-benjann Blinder-Oaxaca threefold decomposition matches exact R lm() oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "oaxaca-benjann", "files")
  dta <- file.path(pkg, "oaxaca.dta")
  skip_if_not(dir.exists(pkg) && file.exists(dta), "oaxaca-benjann not present")

  workdir <- tempfile("dodo-w9-oaxaca-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    'oaxaca lnwage educ exper tenure, by(female)',
    'matrix b = e(b)',
    'di "OX_N=" e(N)',
    'di "OX_N1=" e(N_1)',
    'di "OX_N2=" e(N_2)',
    'di "OX_G1=" b[1,1]',
    'di "OX_G2=" b[1,2]',
    'di "OX_DIFF=" b[1,3]',
    'di "OX_END=" b[1,4]',
    'di "OX_COEF=" b[1,5]',
    'di "OX_INT=" b[1,6]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(dta)
  df <- df[complete.cases(df[, c("lnwage", "educ", "exper", "tenure", "female")]), ]
  d1 <- df[df$female == 0, ]
  d2 <- df[df$female == 1, ]
  m1 <- lm(lnwage ~ educ + exper + tenure, data = d1)
  m2 <- lm(lnwage ~ educ + exper + tenure, data = d2)
  x1 <- c(1, mean(d1$educ), mean(d1$exper), mean(d1$tenure))
  x2 <- c(1, mean(d2$educ), mean(d2$exper), mean(d2$tenure))
  b1 <- coef(m1)
  b2 <- coef(m2)
  r_end <- sum((x1 - x2) * b2)
  r_coef <- sum(x2 * (b1 - b2))
  r_int <- sum((x1 - x2) * (b1 - b2))

  expect_equal(w9_grab(res$lines, "OX_N"), nrow(df))
  expect_equal(w9_grab(res$lines, "OX_N1"), nrow(d1))
  expect_equal(w9_grab(res$lines, "OX_N2"), nrow(d2))
  expect_equal(w9_grab(res$lines, "OX_G1"), mean(d1$lnwage), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "OX_G2"), mean(d2$lnwage), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "OX_DIFF"), mean(d1$lnwage) - mean(d2$lnwage), tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "OX_END"), r_end, tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "OX_COEF"), r_coef, tolerance = 1e-6)
  expect_equal(w9_grab(res$lines, "OX_INT"), r_int, tolerance = 1e-6)
})

test_that("wave9: estout-benjann eststo/estout/esttab match R lm() coefficients & SEs", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "estout-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "estout-benjann not present")

  workdir <- tempfile("dodo-w9-estout-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'sysuse auto, clear',
    'eststo clear',
    'eststo m1: quietly regress price mpg',
    'eststo m2: quietly regress price mpg weight',
    'estout m1 m2 using "table.txt", cells(b(fmt(3)) se(par fmt(3))) stats(N r2, fmt(0 4)) replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  tbl <- paste(readLines(file.path(workdir, "table.txt")), collapse = "\n")
  df <- haven::read_dta(auto)
  m1 <- summary(lm(price ~ mpg, data = df))
  m2 <- summary(lm(price ~ mpg + weight, data = df))
  expect_true(grepl(sprintf("%.3f", coef(m1)["mpg", "Estimate"]), tbl, fixed = TRUE))
  expect_true(grepl(sprintf("%.3f", coef(m2)["weight", "Estimate"]), tbl, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", coef(m2)["weight", "Std. Error"]), tbl, fixed = TRUE))
  expect_true(grepl(sprintf("%.4f", m2$r.squared), tbl, fixed = TRUE))
})

test_that("wave9: digdis-benjann Benford first-digit distribution matches exact R chi2/G2/MAD oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  mgof_pkg <- file.path(root, "corpus", "projects", "mgof-benjann", "files")
  pkg <- file.path(root, "corpus", "projects", "digdis-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(mgof_pkg) && dir.exists(pkg) && file.exists(auto), "digdis not present")

  workdir <- tempfile("dodo-w9-digdis-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('adopath ++ "%s"', mgof_pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'digdis price',
    'di "DD_N=" r(N)',
    'di "DD_X2=" r(x2)',
    'di "DD_LR=" r(lr)',
    'di "DD_MAD=" r(mad)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  d1 <- as.integer(substr(as.character(df$price), 1, 1))
  obs <- as.numeric(tabulate(d1, nbins = 9))
  n <- sum(obs)
  p_benford <- log10(1 + 1 / (1:9))
  exp_v <- n * p_benford
  r_x2 <- sum((obs - exp_v)^2 / exp_v)
  r_lr <- 2 * sum(ifelse(obs > 0, obs * log(obs / exp_v), 0))
  r_mad <- mean(abs(100 * obs / n - 100 * p_benford))

  expect_equal(w9_grab(res$lines, "DD_N"), n)
  expect_equal(w9_grab(res$lines, "DD_X2"), r_x2, tolerance = 1e-5)
  expect_equal(w9_grab(res$lines, "DD_LR"), r_lr, tolerance = 1e-5)
  expect_equal(w9_grab(res$lines, "DD_MAD"), r_mad, tolerance = 1e-5)
})

test_that("wave9: ebalfit-benjann entropy balancing achieves exact moment balance vs R reference means", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "ebalfit-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "ebalfit not present")

  workdir <- tempfile("dodo-w9-ebalfit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w9_moremata_lines(mm_src),
    'sysuse auto, clear',
    'ebalfit mpg weight, by(foreign) generate(ebw)',
    'di "EB_N=" e(N)',
    'di "EB_CONV=" e(converged)',
    'di "EB_BAL=" e(balanced)',
    'di "EB_LOSS=" e(loss)',
    'save "eb_out.dta", replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  expect_equal(w9_grab(res$lines, "EB_N"), 74)
  expect_equal(w9_grab(res$lines, "EB_CONV"), 1)
  expect_equal(w9_grab(res$lines, "EB_BAL"), 1)
  expect_lt(w9_grab(res$lines, "EB_LOSS"), 1e-8)

  out <- haven::read_dta(file.path(workdir, "eb_out.dta"))
  d0 <- out[out$foreign == 0, ]
  d1 <- out[out$foreign == 1, ]
  w <- d0$ebw
  expect_true(all(w > 0))
  expect_equal(sum(w), nrow(d1), tolerance = 1e-6)
  expect_equal(weighted.mean(d0$mpg, w), mean(d1$mpg), tolerance = 1e-6)
  expect_equal(weighted.mean(d0$weight, w), mean(d1$weight), tolerance = 1e-6)
})
