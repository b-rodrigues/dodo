# Wave 7: end-to-end verification of 9 MIT-licensed Stata packages from the
# local corpus against upstream certification suites, real Stata .tex ground
# truth, and independent R oracles.

test_that("wave7: davnika-stringtocode passes all 24 upstream Stata 18 test groups", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "davnika-stringtocode", "files")
  skip_if_not(dir.exists(pkg), "stringtocode package not present")

  workdir <- tempfile("dodo-w7-stringtocode-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "stringtocode_tests.do"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("All 24 stringtocode test groups passed.", res$lines, fixed = TRUE)))
})

test_that("wave7: janetmalzahn-megamerge passes full minimerge + megamerge test suite", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "janetmalzahn-megamerge", "files")
  skip_if_not(dir.exists(pkg), "megamerge package not present")

  workdir <- tempfile("dodo-w7-megamerge-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "tests/run_tests.do"'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)))
})

test_that("wave7: fre-benjann frequency tables match exact R table() oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "fre-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "fre-benjann or auto.dta not present")

  workdir <- tempfile("dodo-w7-fre-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'sysuse auto, clear',
    'fre foreign',
    'di "FRE_F_N=" r(N)',
    'di "FRE_F_R=" r(r)',
    'di "FRE_F_V=" r(N_valid)',
    'fre rep78',
    'di "FRE_R_N=" r(N)',
    'di "FRE_R_R=" r(r)',
    'di "FRE_R_V=" r(N_valid)',
    'di "FRE_R_M=" r(N_missing)'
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

  df <- haven::read_dta(auto)
  expect_equal(grab("FRE_F_N"), nrow(df))
  expect_equal(grab("FRE_F_R"), length(unique(df$foreign)))
  expect_equal(grab("FRE_F_V"), sum(!is.na(df$foreign)))
  expect_equal(grab("FRE_R_N"), nrow(df))
  expect_equal(grab("FRE_R_V"), sum(!is.na(df$rep78)))
  expect_equal(grab("FRE_R_M"), sum(is.na(df$rep78)))
  expect_true(any(grepl("Domestic", res$lines, fixed = TRUE)))
  expect_true(any(grepl("70.27", res$lines, fixed = TRUE)))
})

test_that("wave7: fairlie-benjann nonlinear decomposition matches exact independent R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "fairlie-benjann", "files")
  hc_dta <- file.path(pkg, "homecomp.dta")
  skip_if_not(dir.exists(pkg) && file.exists(hc_dta), "fairlie-benjann not present")

  workdir <- tempfile("dodo-w7-fairlie-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', hc_dta),
    'fairlie homecomp female age hsgrad somecol college married if white==1 | black==1, by(black) reps(25)',
    'di "FL_N=" e(N)',
    'di "FL_N0=" e(N_0)',
    'di "FL_N1=" e(N_1)',
    'di "FL_P0=" e(pr_0)',
    'di "FL_P1=" e(pr_1)',
    'di "FL_DIFF=" e(diff)',
    'di "FL_EXPL=" e(expl)'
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

  hc <- haven::read_dta(hc_dta)
  hc <- hc[hc$white == 1 | hc$black == 1, ]
  hc <- hc[complete.cases(hc[, c("homecomp","female","age","hsgrad","somecol","college","married","black")]), ]
  g0 <- hc[hc$black == 0, ]
  g1 <- hc[hc$black == 1, ]
  p0 <- mean(g0$homecomp != 0)
  p1 <- mean(g1$homecomp != 0)
  fit0 <- glm(homecomp ~ female + age + hsgrad + somecol + college + married, data = g0, family = binomial())
  expl <- mean(predict(fit0, newdata = g0, type = "response")) -
          mean(predict(fit0, newdata = g1, type = "response"))

  expect_equal(grab("FL_N"), nrow(hc))
  expect_equal(grab("FL_N0"), nrow(g0))
  expect_equal(grab("FL_N1"), nrow(g1))
  expect_equal(grab("FL_P0"), p0, tolerance = 1e-6)
  expect_equal(grab("FL_P1"), p1, tolerance = 1e-6)
  expect_equal(grab("FL_DIFF"), p0 - p1, tolerance = 1e-6)
  expect_equal(grab("FL_EXPL"), expl, tolerance = 1e-6)
})

test_that("wave7: erepost-benjann reposts transformed e(b)/e(V) matching R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "erepost-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "erepost-benjann or auto.dta not present")

  workdir <- tempfile("dodo-w7-erepost-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'sysuse auto, clear',
    'regress price mpg weight',
    'matrix b2 = e(b) * 2',
    'matrix V4 = e(V) * 4',
    'erepost b = b2 V = V4, drop(F)',
    'di "ER_B_MPG=" _b[mpg]',
    'di "ER_SE_MPG=" _se[mpg]',
    'di "ER_N=" e(N)',
    'di "ER_F=" e(F)'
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

  fit <- lm(price ~ mpg + weight, data = haven::read_dta(auto))
  sm <- summary(fit)$coefficients
  expect_equal(grab("ER_B_MPG"), 2 * unname(sm["mpg", "Estimate"]), tolerance = 1e-6)
  expect_equal(grab("ER_SE_MPG"), 2 * unname(sm["mpg", "Std. Error"]), tolerance = 1e-6)
  expect_equal(grab("ER_N"), nobs(fit))
  er_f_ln <- grep("^ER_F=", res$lines, value = TRUE)
  expect_equal(trimws(sub("^ER_F=", "", er_f_ln[length(er_f_ln)])), ".")
})

test_that("wave7: dearfh-twopartlog passes full replication script and matches R GSLT oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "dearfh-twopartlog", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "twopartlog or auto.dta not present")

  workdir <- tempfile("dodo-w7-twopartlog-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    'do "test_example_do.do"',
    'twopartlog y x, generate(trans_check) method(gslt) c_fixed(1)',
    'di "TPL_ELAST=" e(elasticity)',
    'di "TPL_C=" e(c_opt)',
    'matrix b = e(b)',
    'di "TPL_B1=" b[1, 1]',
    'di "TPL_B2=" b[1, 2]',
    'di "TPL_B3=" b[1, 3]'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = TRUE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("MASTER REPLICATION COMPLETED SUCCESSFULLY", res$lines, fixed = TRUE)))

  grab <- function(tag) {
    ln <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
    as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
  }

  df <- haven::read_dta(auto)
  y <- log(df$price)
  x <- ifelse(df$foreign == 0, 0, df$weight * 0.5)
  d_zero <- as.numeric(x == 0)
  z <- ifelse(x > 0, log(x + 1), 0)
  b <- coef(lm(y ~ d_zero + z))
  r_elast <- mean(b["z"] * x[x > 0] / (x[x > 0] + 1))

  expect_equal(grab("TPL_C"), 1.0, tolerance = 1e-8)
  expect_equal(grab("TPL_B1"), unname(b["d_zero"]), tolerance = 1e-4)
  expect_equal(grab("TPL_B2"), unname(b["z"]), tolerance = 1e-4)
  expect_equal(grab("TPL_B3"), unname(b["(Intercept)"]), tolerance = 1e-4)
  expect_equal(grab("TPL_ELAST"), r_elast, tolerance = 1e-4)
})

test_that("wave7: reifjulian-texsave matches real Stata align1.tex and align2.tex ground truth", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "reifjulian-texsave", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg) && file.exists(auto), "texsave or auto.dta not present")

  workdir <- tempfile("dodo-w7-texsave-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  file.copy(auto, file.path(workdir, "test", "auto.dta"))

  driver <- file.path(workdir, "test", "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(workdir, "src")),
    'sysuse auto.dta, clear',
    'texsave make trunk price if price > 8000 using "out_align1.tex", title(MPG and trunk space) align(Lcc) footnote(Variable trunk measured in cubic feet) replace',
    'texsave make trunk price if price > 8000 using "out_align2.tex", title(MPG and trunk space) align(lcR) footnote(Variable trunk measured in cubic feet) replace'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = file.path(workdir, "test"),
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  norm_lines <- function(path) trimws(readLines(path, warn = FALSE))
  expect_equal(
    norm_lines(file.path(workdir, "test", "out_align1.tex")),
    norm_lines(file.path(workdir, "test", "align1.tex"))
  )
  expect_equal(
    norm_lines(file.path(workdir, "test", "out_align2.tex")),
    norm_lines(file.path(workdir, "test", "align2.tex"))
  )
})

test_that("wave7: reifjulian-svret and kleindaniel81-markobs match independent R oracles", {
  root <- repo_root()
  svret_pkg <- file.path(root, "corpus", "projects", "reifjulian-svret", "files")
  markobs_pkg <- file.path(root, "corpus", "projects", "kleindaniel81-markobs", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(svret_pkg) && dir.exists(markobs_pkg) && file.exists(auto), "svret/markobs not present")

  workdir <- tempfile("dodo-w7-svret-markobs-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(auto, file.path(workdir, "auto.dta"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', svret_pkg),
    sprintf('adopath ++ "%s"', file.path(svret_pkg, "src")),
    sprintf('adopath ++ "%s"', markobs_pkg),
    sprintf('adopath ++ "%s"', file.path(markobs_pkg, "source")),
    'sysuse auto, clear',
    'markobs touse if foreign == 0',
    'markobs touse price mpg rep78',
    'count if touse == 1',
    'di "MO_N=" r(N)',
    'regress price mpg weight',
    'svret e',
    'save "svret_out.dta", replace'
  ), driver)

  res <- run_dodo(
    driver,
    workdir = workdir,
    extra_args = "--allow-gui-noop",
    ignore_cd = FALSE,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  mo_line <- grep("^MO_N=", res$lines, value = TRUE)
  expect_equal(
    as.numeric(sub("^MO_N=", "", mo_line[length(mo_line)])),
    sum(df$foreign == 0 & !is.na(df$price) & !is.na(df$mpg) & !is.na(df$rep78))
  )

  sv <- haven::read_dta(file.path(workdir, "svret_out.dta"))
  expect_equal(nrow(sv), 1L)
  expect_true(all(c("e_N", "e_r2", "e_r2_a", "e_rmse", "e_cmd") %in% names(sv)))
  fit <- lm(price ~ mpg + weight, data = df)
  sm <- summary(fit)
  expect_equal(as.numeric(sv$e_N[1]), nobs(fit))
  expect_equal(as.numeric(sv$e_r2[1]), sm$r.squared, tolerance = 1e-5)
  expect_equal(as.numeric(sv$e_r2_a[1]), sm$adj.r.squared, tolerance = 1e-5)
  expect_equal(as.numeric(sv$e_rmse[1]), sm$sigma, tolerance = 1e-3)
  expect_equal(as.character(sv$e_cmd[1]), "regress")
})
