# Curated community Stata packages unlocked from the enriched corpus:
#   - stata-summarizeby-econcz (MIT)
#   - oaxaca-benjann (MIT)
#   - stata-ethiodate-guturago (GPL-3.0)
#   - here-korenmiklos (MIT)
# Every package runs unmodified upstream .ado files end-to-end and is checked
# against upstream certification suites or exact R analytical oracles.

test_that("corpus: stata-summarizeby upstream certification passes 17/17 assertions", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "stata-summarizeby-econcz", "files")
  cert <- file.path(proj, "summarizeby_certification.do")
  auto_dir <- file.path(
    root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files"
  )
  skip_if_not(
    file.exists(cert) && file.exists(file.path(auto_dir, "auto.dta")),
    "stata-summarizeby or auto.dta not present"
  )

  workdir <- tempfile("dodo-summarizeby-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "run_sby.do")
  writeLines(c(
    sprintf('global SBY "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    sprintf('do "%s"', normalizePath(cert, winslash = "/"))
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  ok_lines <- grep("^T\\|[^|]+\\|ok$", res$lines, value = TRUE)
  fail_lines <- grep("^T\\|[^|]+\\|FAIL$", res$lines, value = TRUE)
  expect_equal(length(fail_lines), 0L, info = paste(fail_lines, collapse = "\n"))
  expect_equal(length(ok_lines), 17L, info = res$output)
  expect_true(any(grepl("^T\\|DONE$", res$lines)), info = res$output)
})

test_that("corpus: benjann/oaxaca 3-fold and 2-fold decompositions match exact R Delta-method oracle", {
  proj <- file.path(repo_root(), "corpus", "projects", "oaxaca-benjann", "files")
  ado <- file.path(proj, "oaxaca.ado")
  dta <- file.path(proj, "oaxaca.dta")
  skip_if_not(file.exists(ado) && file.exists(dta), "oaxaca-benjann corpus project not present")
  skip_if_not_installed("haven")

  # Independent exact R analytical oracle (Jann 2008 OLS + Delta-method VCE).
  df <- haven::read_dta(dta)
  df <- df[complete.cases(df[, c("lnwage", "educ", "exper", "tenure", "female")]), ]
  d1 <- df[df$female == 0, ]
  d2 <- df[df$female == 1, ]
  m1 <- lm(lnwage ~ educ + exper + tenure, data = d1)
  m2 <- lm(lnwage ~ educ + exper + tenure, data = d2)
  b1 <- coef(m1); b2 <- coef(m2)
  V1 <- vcov(m1); V2 <- vcov(m2)
  X1 <- model.matrix(m1); X2 <- model.matrix(m2)
  x1 <- colMeans(X1); x2 <- colMeans(X2)
  Vx1 <- cov(X1) / nrow(X1); Vx2 <- cov(X2) / nrow(X2)

  # 3-fold: group_1, group_2, difference, endowments, coefficients, interaction
  dx <- x1 - x2
  db <- b1 - b2
  g1 <- sum(x1 * b1); g2 <- sum(x2 * b2); diff <- g1 - g2
  endow <- sum(dx * b2); coefs <- sum(x2 * db); inter <- sum(dx * db)
  se_g1 <- sqrt(drop(t(b1) %*% Vx1 %*% b1 + t(x1) %*% V1 %*% x1))
  se_g2 <- sqrt(drop(t(b2) %*% Vx2 %*% b2 + t(x2) %*% V2 %*% x2))
  se_diff <- sqrt(se_g1^2 + se_g2^2)
  se_endow <- sqrt(drop(t(b2) %*% (Vx1 + Vx2) %*% b2 + t(dx) %*% V2 %*% dx))
  se_coefs <- sqrt(drop(t(db) %*% Vx2 %*% db + t(x2) %*% (V1 + V2) %*% x2))
  se_inter <- sqrt(drop(t(db) %*% (Vx1 + Vx2) %*% db + t(dx) %*% (V1 + V2) %*% dx))
  ref_3fold_b <- c(g1, g2, diff, endow, coefs, inter)
  ref_3fold_se <- c(se_g1, se_g2, se_diff, se_endow, se_coefs, se_inter)

  twofold_ref <- function(w) {
    bstar <- w * b1 + (1 - w) * b2
    xw <- w * x2 + (1 - w) * x1
    E <- sum(dx * bstar)
    U <- sum(xw * db)
    vE <- drop(t(bstar) %*% (Vx1 + Vx2) %*% bstar +
                 (w^2) * t(dx) %*% V1 %*% dx +
                 ((1 - w)^2) * t(dx) %*% V2 %*% dx)
    vU <- drop(((1 - w)^2) * t(db) %*% Vx1 %*% db +
                 (w^2) * t(db) %*% Vx2 %*% db +
                 t(xw) %*% (V1 + V2) %*% xw)
    list(b = c(g1, g2, diff, E, U), se = c(se_g1, se_g2, se_diff, sqrt(vE), sqrt(vU)))
  }
  ref_w1 <- twofold_ref(1)
  ref_w0 <- twofold_ref(0)

  workdir <- tempfile("dodo-oaxaca-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  driver <- file.path(workdir, "run_oaxaca.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('use "%s", clear', normalizePath(dta, winslash = "/")),
    "quietly oaxaca lnwage educ exper tenure, by(female)",
    "matrix b3 = e(b)",
    "matrix V3 = e(V)",
    'display "F3_B=" %16.12f b3[1,1] "," %16.12f b3[1,2] "," %16.12f b3[1,3] "," %16.12f b3[1,4] "," %16.12f b3[1,5] "," %16.12f b3[1,6]',
    'display "F3_SE=" %16.12f sqrt(V3[1,1]) "," %16.12f sqrt(V3[2,2]) "," %16.12f sqrt(V3[3,3]) "," %16.12f sqrt(V3[4,4]) "," %16.12f sqrt(V3[5,5]) "," %16.12f sqrt(V3[6,6])',
    "quietly oaxaca lnwage educ exper tenure, by(female) weight(1)",
    "matrix bw1 = e(b)",
    "matrix Vw1 = e(V)",
    'display "W1_B=" %16.12f bw1[1,1] "," %16.12f bw1[1,2] "," %16.12f bw1[1,3] "," %16.12f bw1[1,4] "," %16.12f bw1[1,5]',
    'display "W1_SE=" %16.12f sqrt(Vw1[1,1]) "," %16.12f sqrt(Vw1[2,2]) "," %16.12f sqrt(Vw1[3,3]) "," %16.12f sqrt(Vw1[4,4]) "," %16.12f sqrt(Vw1[5,5])',
    "quietly oaxaca lnwage educ exper tenure, by(female) weight(0)",
    "matrix bw0 = e(b)",
    "matrix Vw0 = e(V)",
    'display "W0_B=" %16.12f bw0[1,1] "," %16.12f bw0[1,2] "," %16.12f bw0[1,3] "," %16.12f bw0[1,4] "," %16.12f bw0[1,5]',
    'display "W0_SE=" %16.12f sqrt(Vw0[1,1]) "," %16.12f sqrt(Vw0[2,2]) "," %16.12f sqrt(Vw0[3,3]) "," %16.12f sqrt(Vw0[4,4]) "," %16.12f sqrt(Vw0[5,5])'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  parse_vec <- function(key) {
    ln <- grep(paste0("^", key, "="), res$lines, value = TRUE)[1]
    as.numeric(strsplit(sub(paste0("^", key, "="), "", ln), ",", fixed = TRUE)[[1]])
  }
  expect_equal(parse_vec("F3_B"), ref_3fold_b, tolerance = 1e-8)
  expect_equal(parse_vec("F3_SE"), ref_3fold_se, tolerance = 1e-8)
  expect_equal(parse_vec("W1_B"), ref_w1$b, tolerance = 1e-8)
  expect_equal(parse_vec("W1_SE"), ref_w1$se, tolerance = 1e-8)
  expect_equal(parse_vec("W0_B"), ref_w0$b, tolerance = 1e-8)
  expect_equal(parse_vec("W0_SE"), ref_w0$se, tolerance = 1e-8)
})

test_that("corpus: stata-ethiodate passes 1,501-year round-trip suite and historical dates", {
  proj <- file.path(repo_root(), "corpus", "projects", "stata-ethiodate-guturago", "files")
  ado_dir <- file.path(proj, "ado")
  script <- file.path(proj, "test", "test-ethiodate.do")
  skip_if_not(file.exists(script) && dir.exists(ado_dir), "stata-ethiodate corpus project not present")

  workdir <- tempfile("dodo-ethiodate-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "run_ethiodate.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(ado_dir, winslash = "/")),
    sprintf('do "%s"', normalizePath(script, winslash = "/")),
    # Verify exact known historical Ethiopian <-> Gregorian conversions:
    # Meskerem 1, 2000 EC == 2007-09-12 GC (Ethiopian Millennium)
    # Meskerem 1, 2016 EC == 2023-09-12 GC
    # Meskerem 1, 2017 EC == 2024-09-11 GC
    "clear",
    "set obs 3",
    "gen ey = cond(_n==1, 2000, cond(_n==2, 2016, 2017))",
    "gen em = 1",
    "gen ed = 1",
    "to_gregorian ey em ed, gre_date(gd)",
    "assert gd[1] == mdy(9, 12, 2007)",
    "assert gd[2] == mdy(9, 12, 2023)",
    "assert gd[3] == mdy(9, 11, 2024)",
    "to_ethiopian gd, eth_year(ey2) eth_month(em2) eth_day(ed2)",
    "assert ey2 == ey & em2 == em & ed2 == ed",
    'display "ETHIODATE_OK"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_false(any(grepl("Date conversion was not correct", res$lines, fixed = TRUE)))
  expect_false(any(grepl("number of observation has changed", res$lines, fixed = TRUE)))
  expect_true(any(grepl("ETHIODATE_OK", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: korenmiklos/here discovers project root via .here and returns r(here)", {
  proj <- file.path(repo_root(), "corpus", "projects", "here-korenmiklos", "files")
  ado <- file.path(proj, "here.ado")
  skip_if_not(file.exists(ado), "here-korenmiklos corpus project not present")

  workdir <- tempfile("dodo-here-")
  nested <- file.path(workdir, "sub", "deep")
  dir.create(nested, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  writeLines("", file.path(workdir, ".here"))

  driver <- file.path(workdir, "run_here.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('cd "%s"', normalizePath(nested, winslash = "/")),
    "here",
    'display "HERE_RES=" r(here)',
    'display "PWD_AFTER=" c(pwd)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expected_root <- paste0(normalizePath(workdir, winslash = "/"), "/")
  expected_nested <- normalizePath(nested, winslash = "/")
  here_ln <- grep("^HERE_RES=", res$lines, value = TRUE)[1]
  pwd_ln <- grep("^PWD_AFTER=", res$lines, value = TRUE)[1]
  expect_identical(sub("^HERE_RES=", "", here_ln), expected_root)
  expect_identical(sub("^PWD_AFTER=", "", pwd_ln), expected_nested)
})
