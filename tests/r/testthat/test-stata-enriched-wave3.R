# End-to-end oracle tests for Wave 3 newly unlocked open-licensed Stata/Mata
# packages from the curated corpus:
#   - ericabooth/writeinput-stata (MIT): full upstream test_writeinput.do (Tests 1-14f)
#   - ericabooth/undummy-stata-public (MIT): full upstream test_undummy.do
#   - ericabooth/nearmrg-stata (MIT): full upstream test_nearmrg.do
#   - bojeryd91/stata-jtools (MIT): jcollapse (weighted [aw=w] vs collapse + R oracle)
#     and jmerge/jjoinby (1:1, m:1, 1:m, rcof error restoration, joinby)
#   - ericabooth/peerpick-stata-public (MIT): peerpick_test01_methods.do (all 9 methods)
#     and peerpick_test02_panel_subcommands.do (trajectory, synth NNLS, spec, placebo, stability)
#   - ytoyinyusuf/prog-xtutest (MIT): simulated CCE/MG + APEC CCE/MG/CCEP/FE/RE/IV + R FE oracle

test_that("corpus: ericabooth/writeinput-stata passes full upstream test_writeinput.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-writeinput-stata", "files")
  script <- file.path(proj, "test_writeinput.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-writeinput-stata or auto.dta not present"
  )

  workdir <- tempfile("dodo-writeinput-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_wi.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_writeinput.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: ericabooth/undummy passes full upstream test_undummy.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-undummy-stata-public", "files")
  script <- file.path(proj, "test_undummy.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-undummy-stata-public or auto.dta not present"
  )

  workdir <- tempfile("dodo-undummy-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_ud.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_undummy.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: ericabooth/nearmrg passes full upstream test_nearmrg.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-nearmrg-stata", "files")
  script <- file.path(proj, "test_nearmrg.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-nearmrg-stata or auto.dta not present"
  )

  workdir <- tempfile("dodo-nearmrg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_nm.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_nearmrg.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: bojeryd91/stata-jtools jcollapse & jmerge/jjoinby match collapse/merge/joinby and R oracle", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "bojeryd91-stata-jtools", "files")
  jc_script <- file.path(proj, "test-jcollapse.do")
  jm_script <- file.path(proj, "test-jmerge.do")
  skip_if_not(file.exists(jc_script) && file.exists(jm_script), "bojeryd91-stata-jtools not present")
  skip_if_not_installed("haven")

  workdir <- tempfile("dodo-jtools-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  # 1. jcollapse (scaled 20k obs / 200 groups for fast CI, plus saving input & collapsed .dta for R oracle)
  jc_lines <- readLines(jc_script, warn = FALSE)
  jc_lines <- sub("set obs  1000000", "set obs 20000", jc_lines, fixed = TRUE)
  jc_lines <- sub("runiformint(1, 5000)", "runiformint(1, 200)", jc_lines, fixed = TRUE)
  jc_lines <- sub("replace x   = . in 1/1000", "replace x = . in 1/100", jc_lines, fixed = TRUE)
  jc_lines <- c(
    jc_lines,
    "assert abs(m - m_j) < 1e-12 & abs(med - med_j) < 1e-12 & abs(s - s_j) < 1e-10 & n == n_j",
    'save "jcollapse_check.dta", replace',
    'use `d\', clear',
    'save "jcollapse_raw.dta", replace',
    'display "JCOLLAPSE_OK"'
  )
  writeLines(jc_lines, file.path(workdir, "test_jc_fast.do"))

  drv_jc <- file.path(workdir, "run_jc.do")
  writeLines(c('adopath ++ "."', 'do "test_jc_fast.do"'), drv_jc)
  res_jc <- run_dodo(drv_jc, workdir = workdir, quiet = FALSE)
  expect_identical(res_jc$status, 0L, info = res_jc$output)
  expect_true(any(grepl("JCOLLAPSE_OK", res_jc$lines, fixed = TRUE)), info = res_jc$output)

  # Independent R oracle for Stata [D] collapse [aw=w]: mean, normalized aweight sum, count
  raw <- haven::read_dta(file.path(workdir, "jcollapse_raw.dta"))
  chk <- haven::read_dta(file.path(workdir, "jcollapse_check.dta"))
  g1 <- raw[raw$g == chk$g[1] & !is.na(raw$x) & raw$w > 0, ]
  r_mean <- sum(g1$w * g1$x) / sum(g1$w)
  r_sum_aw <- r_mean * nrow(g1)
  expect_equal(as.numeric(chk$m_j[1]), r_mean, tolerance = 1e-10)
  expect_equal(as.numeric(chk$s_j[1]), r_sum_aw, tolerance = 1e-9)
  expect_equal(as.numeric(chk$n_j[1]), nrow(g1), tolerance = 0)

  # 2. jmerge & jjoinby (scaled 10k/20k obs for fast CI, testing 1:1, m:1, 1:m, rcof 459/198/111, jjoinby)
  jm_lines <- readLines(jm_script, warn = FALSE)
  jm_lines <- gsub("100000", "10000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("200000", "20000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("60000", "6000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("30000", "3000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("25000", "2500", jm_lines, fixed = TRUE)
  jm_lines <- gsub("20000", "2000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("15000", "1500", jm_lines, fixed = TRUE)
  jm_lines <- gsub("10001", "1001", jm_lines, fixed = TRUE)
  jm_lines <- gsub("50001", "5001", jm_lines, fixed = TRUE)
  jm_lines <- gsub("150000", "15000", jm_lines, fixed = TRUE)
  jm_lines <- gsub("batchsize(1000)", "batchsize(400)", jm_lines, fixed = TRUE)
  writeLines(jm_lines, file.path(workdir, "test_jm_fast.do"))

  drv_jm <- file.path(workdir, "run_jm.do")
  writeLines(c('adopath ++ "."', 'do "test_jm_fast.do"'), drv_jm)
  res_jm <- run_dodo(drv_jm, workdir = workdir, quiet = FALSE)
  expect_identical(res_jm$status, 0L, info = res_jm$output)
  expect_true(any(grepl("jjoinby with unmatched(both) passed", res_jm$lines, fixed = TRUE)), info = res_jm$output)
})

test_that("corpus: ericabooth/peerpick passes upstream test01_methods and test02_panel_subcommands", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-peerpick-stata-public", "files")
  t1 <- file.path(proj, "tests", "peerpick_test01_methods.do")
  t2 <- file.path(proj, "tests", "peerpick_test02_panel_subcommands.do")
  skip_if_not(file.exists(t1) && file.exists(t2), "ericabooth-peerpick-stata-public not present")

  workdir <- tempfile("dodo-peerpick-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  tests_dir <- file.path(workdir, "tests")
  driver <- file.path(tests_dir, "run_pp.do")
  writeLines(c(
    'adopath ++ "../src"',
    'do "peerpick_test01_methods.do"',
    'do "peerpick_test02_panel_subcommands.do"'
  ), driver)

  res <- run_dodo(driver, workdir = tests_dir, extra_args = "--allow-gui-noop", quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("test01_methods: all checks passed", res$lines, fixed = TRUE)), info = res$output)
  expect_true(any(grepl("test02_panel_subcommands: all checks passed", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: ytoyinyusuf/prog-xtutest CCE/MG/CCEP/FE/RE/IV run and FE matches exact R oracle", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ytoyinyusuf-prog-xtutest", "files")
  apec_dta <- file.path(proj, "xtutest_apec.dta")
  example_do <- file.path(proj, "xtutest_example.do")
  skip_if_not(file.exists(apec_dta) && file.exists(example_do), "ytoyinyusuf-prog-xtutest not present")
  skip_if_not_installed("haven")

  # Independent R oracle for within-FE quadratic regression on APEC panel
  df <- haven::read_dta(apec_dta)
  df$lnEF <- log(df$EF)
  df$NET_sq <- df$NET^2
  fit_fe <- lm(lnEF ~ NET + NET_sq + GLB + factor(id) + factor(year), data = df)
  b_net <- unname(coef(fit_fe)["NET"])
  b_sq <- unname(coef(fit_fe)["NET_sq"])
  tp_ref <- -b_net / (2 * b_sq)

  workdir <- tempfile("dodo-xtutest-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  # Run lines 1-50 of upstream xtutest_example.do (CCE, MG, CCEP, FE, RE, IV; excludes GMM xtdpdsys)
  ex_lines <- readLines(example_do, warn = FALSE)[1:50]
  driver <- file.path(workdir, "run_xtu.do")
  writeLines(c(
    'adopath ++ "."',
    ex_lines,
    "quietly xtutest lnEF NET GLB, estimator(fe)",
    'display "FE_OUT=" %18.12f _b[NET] "," %18.12f _b[NET_sq] "," %18.12f e(tp)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  fe_ln <- grep("^FE_OUT=", res$lines, value = TRUE)[1]
  expect_false(is.na(fe_ln), info = res$output)
  fe_vals <- as.numeric(strsplit(sub("^FE_OUT=", "", fe_ln), ",", fixed = TRUE)[[1]])
  expect_equal(fe_vals[1], b_net, tolerance = 1e-8)
  expect_equal(fe_vals[2], b_sq, tolerance = 1e-10)
  expect_equal(fe_vals[3], tp_ref, tolerance = 1e-6)
})
