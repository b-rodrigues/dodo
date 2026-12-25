# Wave 5 end-to-end tests for newly unlocked open-licensed corpus packages.
# Every test runs unmodified upstream .ado/.do files inside a fresh tempdir()
# and verifies outputs against upstream certification suites and/or exact
# independent R numerical oracles.

w5_path <- function(...) file.path(repo_root(), ...)

test_that("stata-summarizeby-econcz: full upstream certification suite passes", {
  pkg_dir <- w5_path("corpus", "projects", "stata-summarizeby-econcz", "files")
  auto_dta <- w5_path("corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg_dir) && file.exists(auto_dta), "summarizeby fixtures not present")

  wd <- tempfile("dodo-w5-summarizeby-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(auto_dta, file.path(wd, "auto.dta"))

  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do summarizeby_certification.do"), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("T\\|DONE", res$lines)), info = paste(tail(res$lines, 20), collapse = "\n"))
})

test_that("econcz-stata-etsauto: full upstream R forecast 9.0.2 certification passes", {
  pkg_dir <- w5_path("corpus", "projects", "econcz-stata-etsauto", "files")
  skip_if_not(dir.exists(pkg_dir), "etsauto fixtures not present")

  wd <- tempfile("dodo-w5-etsauto-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)

  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do etsauto_certification.do"), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("etsauto: all certification checks passed", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))
})

test_that("econcz-stata-xtetsu: full upstream panel ETS certification passes on grunfeld.dta", {
  ets_dir <- w5_path("corpus", "projects", "econcz-stata-etsauto", "files")
  pkg_dir <- w5_path("corpus", "projects", "econcz-stata-xtetsu", "files")
  grunfeld_dta <- w5_path("corpus", "projects", "stpackages-friosavila", "files", "rif", "crif", "grunfeld.dta")
  skip_if_not(dir.exists(ets_dir) && dir.exists(pkg_dir) && file.exists(grunfeld_dta), "xtetsu fixtures not present")

  wd <- tempfile("dodo-w5-xtetsu-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(ets_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(grunfeld_dta, file.path(wd, "grunfeld.dta"))

  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do xtetsu_certification.do"), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("xtetsu: all certification checks passed", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))
})

test_that("stata-xtrevu-econcz: full upstream R rpanelrev 1.1.0 certification passes", {
  pkg_dir <- w5_path("corpus", "projects", "stata-xtrevu-econcz", "files")
  grunfeld_dta <- w5_path("corpus", "projects", "stpackages-friosavila", "files", "rif", "crif", "grunfeld.dta")
  skip_if_not(dir.exists(pkg_dir) && file.exists(grunfeld_dta), "xtrevu fixtures not present")

  wd <- tempfile("dodo-w5-xtrevu-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(grunfeld_dta, file.path(wd, "grunfeld.dta"))

  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do xtrevu_certification.do"), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("xtrevu: all certification checks passed", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))
})

test_that("econcz-stata-xtimportu: full 352-line upstream certification suite passes", {
  pkg_dir <- w5_path("corpus", "projects", "econcz-stata-xtimportu", "files")
  auto_dta <- w5_path("corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg_dir) && file.exists(auto_dta), "xtimportu fixtures not present")

  wd <- tempfile("dodo-w5-xtimportu-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(auto_dta, file.path(wd, "auto.dta"))

  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do xtimportu_certification.do"), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("xtimportu: all certification checks passed", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))
})

test_that("dearfh-ihsretran: upstream test passes and matches independent R IHS smearing oracle", {
  pkg_dir <- w5_path("corpus", "projects", "dearfh-ihsretran", "files")
  auto_dta <- w5_path("corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg_dir) && file.exists(auto_dta), "ihsretran fixtures not present")

  wd <- tempfile("dodo-w5-ihsretran-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)
  file.copy(auto_dta, file.path(wd, "auto.dta"))

  # 1. Run full upstream test_ihsretran.do (uses --ignore-cd for author's Windows path)
  driver <- file.path(wd, "run_cert.do")
  writeLines(c("adopath ++ .", "do test_ihsretran.do"), driver)
  res <- run_dodo(driver, workdir = wd, ignore_cd = TRUE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("All tests completed successfully", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))

  # 2. Exact independent R oracle on auto.dta: ihs(price) ~ weight + length
  df <- haven::read_dta(auto_dta)
  theta <- 1
  y_ihs <- asinh(theta * df$price)
  fit <- lm(y_ihs ~ weight + length, data = df)
  xb <- fitted(fit)
  u <- resid(fit)
  duan <- mean(exp(u))
  pred_r <- 0.5 * (exp(xb) * duan - exp(-xb) / duan) / theta
  dmu <- 0.5 * (exp(xb) * duan + exp(-xb) / duan) / theta
  ame_weight_r <- mean(dmu) * coef(fit)[["weight"]]
  ame_length_r <- mean(dmu) * coef(fit)[["length"]]

  oracle_do <- file.path(wd, "oracle.do")
  writeLines(c(
    "adopath ++ .",
    "sysuse auto, clear",
    "ihsretran price weight length, generate(pred_price)",
    "save out_ihs.dta, replace",
    "di \"ORACLE_DUAN=\" r(duan)"
  ), oracle_do)
  res2 <- run_dodo(oracle_do, workdir = wd, ignore_cd = TRUE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res2$status, 0L, info = res2$output)

  out_df <- haven::read_dta(file.path(wd, "out_ihs.dta"))
  expect_equal(as.numeric(out_df$pred_price), as.numeric(pred_r), tolerance = 1e-4)

  duan_line <- grep("^ORACLE_DUAN=", res2$lines, value = TRUE)[1]
  expect_equal(as.numeric(sub("^ORACLE_DUAN=", "", duan_line)), duan, tolerance = 1e-8)

  # Parse printed margins table from ihsretran output (last occurrences)
  w_line <- tail(grep("^\\s+weight\\s+\\|", res2$lines, value = TRUE), 1)
  l_line <- tail(grep("^\\s+length\\s+\\|", res2$lines, value = TRUE), 1)
  ame_w_dodo <- as.numeric(strsplit(trimws(sub(".*\\|", "", w_line)), "\\s+")[[1]][1])
  ame_l_dodo <- as.numeric(strsplit(trimws(sub(".*\\|", "", l_line)), "\\s+")[[1]][1])
  expect_equal(ame_w_dodo, ame_weight_r, tolerance = 1e-4)
  expect_equal(ame_l_dodo, ame_length_r, tolerance = 1e-4)
})

test_that("gratzt-coef-stability-oster: upstream example matches independent R Oster (2019) oracle", {
  pkg_dir <- w5_path("corpus", "projects", "gratzt-coef-stability-oster", "files")
  auto_dta <- w5_path("corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(pkg_dir) && file.exists(auto_dta), "coef-stability-oster fixtures not present")

  wd <- tempfile("dodo-w5-oster-")
  dir.create(file.path(wd, "Coef-Stability-Oster"), recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), file.path(wd, "Coef-Stability-Oster"), recursive = TRUE)
  file.copy(file.path(pkg_dir, "auto_example.do"), file.path(wd, "auto_example.do"))
  file.copy(auto_dta, file.path(wd, "auto.dta"))

  res <- run_dodo(file.path(wd, "auto_example.do"), workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)

  df <- haven::read_dta(auto_dta)
  m0 <- lm(mpg ~ gear_ratio, data = df)
  m1 <- lm(mpg ~ gear_ratio + price + weight + length + displacement, data = df)
  b0 <- coef(m0)[["gear_ratio"]]
  r0 <- summary(m0)$r.squared
  b1 <- coef(m1)[["gear_ratio"]]
  r1 <- summary(m1)$r.squared
  rmax <- 0.75
  delta_in <- 0.5
  beta_adj_r <- b1 - delta_in * (b0 - b1) * (rmax - r1) / (r1 - r0)
  delta_zero_r <- (b1 / (b0 - b1)) * ((r1 - r0) / (rmax - r1))

  adj_lines <- grep("Adjusted Beta with Rmax = 0\\.75 and Delta = 0\\.5:", res$lines, value = TRUE)
  del_lines <- grep("^Delta:", res$lines, value = TRUE)
  expect_true(length(adj_lines) >= 1 && length(del_lines) >= 1)
  beta_adj_dodo <- as.numeric(trimws(sub(".*:", "", adj_lines[1])))
  delta_zero_dodo <- as.numeric(trimws(sub(".*:", "", del_lines[1])))
  expect_equal(beta_adj_dodo, beta_adj_r, tolerance = 1e-8)
  expect_equal(delta_zero_dodo, delta_zero_r, tolerance = 1e-8)
})

test_that("econcz-stata-clspl2: Mata CLSPL2 certification and clspl2 ap models match pyclsp 5.1.0", {
  pkg_dir <- w5_path("corpus", "projects", "econcz-stata-clspl2", "files")
  skip_if_not(dir.exists(pkg_dir), "clspl2 fixtures not present")

  wd <- tempfile("dodo-w5-clspl2-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  file.copy(list.files(pkg_dir, full.names = TRUE), wd, recursive = TRUE)

  driver <- file.path(wd, "run_cert.do")
  writeLines(c(
    "adopath ++ .",
    "quietly do mata_clspl2.mata",
    "do mata_clspl2_certification.do",
    "* Verify clspl2 ap_zd and ap_bounded against pyclsp 5.1.0 reference values",
    "matrix b1 = (10.0 \\ 20.0 \\ 15.0 \\ 15.0)",
    "quietly clspl2 ap, b(b1) m(2) p(2) zerodiagonal",
    "matrix z_ref = (-1.666666666666667 \\ 12.499999999999996 \\ 17.5 \\ 1.6666666666666703)",
    "assert mreldif(e(z), z_ref) < 1e-7",
    "assert e(rank) == 4 & reldif(e(kappaA), 3.2255049266776945) < 1e-8",
    "matrix b2 = (4.0 \\ 6.0 \\ 4.0 \\ 3.0 \\ 3.0 \\ 4.0 \\ 4.0 \\ 1.4 \\ 2.7)",
    "mata: st_matrix(\"M2\", I(12)[(1,7),.])",
    "quietly clspl2 ap, b(b2) m(3) p(4) model(M2) lowerbound(0) upperbound(1.3)",
    "matrix z_ref2 = (1.3 \\ 0.29999999999999616 \\ 1.2666666666666644 \\ 1.2666666666666666 \\ 1.3 \\ 1.3 \\ 1.3 \\ 1.3 \\ 0.2666666666666707 \\ 1.2666666666666608 \\ 1.3 \\ 1.3)",
    "assert mreldif(e(z), z_ref2) < 1e-7",
    "assert e(rank) == 8 & e(n_fixed) == 7 & reldif(e(kappaA), 4.541211137538452) < 1e-8",
    "di \"CLSPL2_WAVE5_OK\""
  ), driver)

  res <- run_dodo(driver, workdir = wd, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(grepl("CLSPL2_WAVE5_OK", res$lines)),
              info = paste(tail(res$lines, 20), collapse = "\n"))
})
