# End-to-end oracle tests for Wave 4 newly unlocked open-licensed Stata/Mata
# packages from the curated corpus:
#   - ericabooth/roisim-stata-public (MIT): full upstream test_roisim.do
#   - avila/mat2tex (MIT): tabstat + matrix stacking + LaTeX output vs R oracle
#   - ericabooth/combineall-stata-public (MIT): full 704-line upstream test_combineall.do
#   - ericabooth/datadictionary-stata-public (MIT): full 775-line upstream test_datadictionary.do
#   - ericabooth/convertanything-stata-public (MIT): full 884-line upstream test_convertanything.do
#   - se-lang/wgtdistrim (GPL-3.0): Beta-distribution weight trimming vs R qbeta() oracle + error contracts
#   - markoledic/ineqrif (MIT): S-Gini & weighted RIF OLS vs exact independent R oracle
#   - ericabooth/suppress-stata-public (MIT): all 11 synthetic disclosure-control tests
#   - cic-kkranker (MIT): Athey-Imbens (2006) Changes-in-Changes vs exact independent R oracle

test_that("corpus: ericabooth/roisim passes full upstream test_roisim.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-roisim-stata-public", "files")
  script <- file.path(proj, "test_roisim.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-roisim-stata-public or auto.dta not present"
  )

  workdir <- tempfile("dodo-roisim-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_roisim.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_roisim.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("all roisim tests passed", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: avila/mat2tex reproduces auto.dta tabstat LaTeX table matching R oracle", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "avila-mat2tex", "files")
  ado <- file.path(proj, "stata", "mat2tex.ado")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(ado) && file.exists(file.path(auto_dir, "auto.dta")),
    "avila-mat2tex or auto.dta not present"
  )

  workdir <- tempfile("dodo-mat2tex-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_mat2tex.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "stata"',
    "sysuse auto, clear",
    "qui tabstat price weight mpg rep78, by(foreign) stat(mean sd min max) save",
    "mat A = r(Stat1)",
    "mat B = r(Stat2)",
    "mat C = A \\ B",
    'mat2tex using "tbl_out.tex", m(C) replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  tex_path <- file.path(workdir, "tbl_out.tex")
  expect_true(file.exists(tex_path))
  tex_lines <- readLines(tex_path)
  expect_equal(length(tex_lines), 9L)

  # Independent R oracle from auto.dta
  auto <- haven::read_dta(file.path(auto_dir, "auto.dta"))
  parse_tex_row <- function(line) {
    parts <- strsplit(sub("\\\\\\\\\\s*$", "", line), "&")[[1]]
    as.numeric(trimws(parts[-1]))
  }
  for (fg in c(0, 1)) {
    sub <- auto[auto$foreign == fg, ]
    base_idx <- if (fg == 0) 2L else 6L
    expected_means <- c(
      mean(sub$price, na.rm = TRUE),
      mean(sub$weight, na.rm = TRUE),
      mean(sub$mpg, na.rm = TRUE),
      mean(sub$rep78, na.rm = TRUE)
    )
    expected_sds <- c(
      sd(sub$price, na.rm = TRUE),
      sd(sub$weight, na.rm = TRUE),
      sd(sub$mpg, na.rm = TRUE),
      sd(sub$rep78, na.rm = TRUE)
    )
    expect_equal(parse_tex_row(tex_lines[base_idx]), expected_means, tolerance = 1e-5)
    expect_equal(parse_tex_row(tex_lines[base_idx + 1L]), expected_sds, tolerance = 1e-5)
  }
})

test_that("corpus: ericabooth/combineall passes full 704-line upstream test_combineall.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-combineall-stata-public", "files")
  script <- file.path(proj, "test_combineall.do")
  skip_if_not(file.exists(script), "ericabooth-combineall-stata-public not present")

  workdir <- tempfile("dodo-combineall-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_combineall.do")
  writeLines(c('adopath ++ "."', 'do "test_combineall.do"'), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("all asserts passed", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: ericabooth/datadictionary passes full 775-line upstream test_datadictionary.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-datadictionary-stata-public", "files")
  script <- file.path(proj, "test_datadictionary.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-datadictionary-stata-public or auto.dta not present"
  )

  workdir <- tempfile("dodo-datadict-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_dd.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_datadictionary.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("ALL TESTS PASSED", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: ericabooth/convertanything passes full 884-line upstream test_convertanything.do", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-convertanything-stata-public", "files")
  script <- file.path(proj, "test_convertanything.do")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(script) && file.exists(file.path(auto_dir, "auto.dta")),
    "ericabooth-convertanything-stata-public or auto.dta not present"
  )

  workdir <- tempfile("dodo-convertanything-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_ca.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    'do "test_convertanything.do"'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_identical(res$status, 0L, info = res$output)
  expect_true(
    any(grepl("ALL TESTS PASSED: convertanything battery complete", res$lines, fixed = TRUE)),
    info = res$output
  )
})

test_that("corpus: se-lang/wgtdistrim matches exact R Beta-trimming oracle and all error contracts", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "se-lang-wgtdistrim", "files")
  ado <- file.path(proj, "wgtdistrim.ado")
  skip_if_not(file.exists(ado), "se-lang-wgtdistrim not present")

  workdir <- tempfile("dodo-wgtdistrim-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_wgt.do")
  writeLines(c(
    'adopath ++ "."',
    "clear",
    "set obs 100",
    "gen double w = 10 + mod(_n * 17, 41)",
    "replace w = 1 in 1",
    "replace w = 500 in 100",
    "wgtdistrim w, generate(double wt) upper(.01)",
    "wgtdistrim w, generate(double wt_both) upper(.01) lower(.01)",
    'save "out_wgt.dta", replace',
    "capture wgtdistrim w, generate(wt) upper(.01)",
    "assert _rc == 110",
    "capture wgtdistrim w, generate(wt5) upper(-.01)",
    "assert _rc == 125",
    "capture wgtdistrim w, generate(wt5) upper(1)",
    "assert _rc == 125",
    "capture wgtdistrim w if w < 1, generate(wt5) upper(.01)",
    "assert _rc == 2000",
    "capture wgtdistrim w in 1, generate(wt5) upper(.01)",
    "assert _rc == 2001",
    "replace w = 0 in 2",
    "capture wgtdistrim w, generate(wt5) upper(.01)",
    "assert _rc == 459",
    "replace w = -.01 in 2",
    "capture wgtdistrim w, generate(wt5) upper(.01)",
    "assert _rc == 402"
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(workdir, "out_wgt.dta"))
  # Independent R oracle for Potter (1990) / Chen et al. (2017) Beta trimming
  r_wgtdistrim <- function(w, lower = 0, upper = 0.01, iter = 10L) {
    w_kt <- as.numeric(w)
    n <- length(w_kt)
    for (i in seq_len(iter)) {
      w_bar <- mean(w_kt)
      s2 <- var(w_kt)
      alpha <- (w_bar * (n * w_bar - 1) / (n * s2)) + 2
      beta <- (n * w_bar - 1) * (alpha - 1)
      # invibetatail(a, b, p) == qbeta(p, a, b, lower.tail = FALSE)
      w_lo <- if (lower == 0) 0 else 1 / (n * qbeta(lower, alpha, beta, lower.tail = FALSE))
      w_hi <- 1 / (n * qbeta(1 - upper, alpha, beta, lower.tail = FALSE))
      k_lo <- w_kt <= w_lo
      k_hi <- w_kt >= w_hi
      if (!any(k_lo | k_hi)) break
      gamma <- (sum(w_kt) - sum(k_lo) * w_lo - sum(k_hi) * w_hi) / sum(w_kt[!(k_lo | k_hi)])
      w_kt <- gamma * w_kt
      w_kt[k_lo] <- w_lo
      w_kt[k_hi] <- w_hi
    }
    w_kt
  }

  w0 <- 10 + ((seq_len(100) * 17) %% 41)
  w0[1] <- 1
  w0[100] <- 500
  expect_equal(as.numeric(out$wt), r_wgtdistrim(w0, lower = 0, upper = 0.01), tolerance = 1e-8)
  expect_equal(as.numeric(out$wt_both), r_wgtdistrim(w0, lower = 0.01, upper = 0.01), tolerance = 1e-8)
  expect_equal(sum(out$wt), sum(w0), tolerance = 1e-10)
})

test_that("corpus: markoledic/ineqrif S-Gini and RIF OLS match exact independent R oracle", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "markoledic-ineqrif", "files")
  ado <- file.path(proj, "ineqrif.ado")
  auto_dir <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files")
  skip_if_not(
    file.exists(ado) && file.exists(file.path(auto_dir, "auto.dta")),
    "markoledic-ineqrif or auto.dta not present"
  )

  workdir <- tempfile("dodo-ineqrif-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_ineqrif.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(auto_dir, winslash = "/")),
    'adopath ++ "."',
    "sysuse auto, clear",
    "gen double w = weight / 1000",
    "ineqrif price",
    "mat B2 = e(b)",
    "mat V2 = e(V)",
    'di "SG2=" %18.12f B2[1,1] " SE2=" %18.12f sqrt(V2[1,1])',
    "ineqrif price [pw=w], statistics(sgini(5)) rif(rif_sg5)",
    "mat B5 = e(b)",
    "mat V5 = e(V)",
    'di "SG5=" %18.12f B5[1,1] " SE5=" %18.12f sqrt(V5[1,1])',
    "regress rif_sg5 mpg foreign",
    "mat BR = e(b)",
    'di "OLS=" %18.12f BR[1,1] "," %18.12f BR[1,2] "," %18.12f BR[1,3]',
    'save "out_rif.dta", replace'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  auto <- haven::read_dta(file.path(auto_dir, "auto.dta"))
  r_sgini <- function(y, w, v) {
    ord <- order(y)
    ys <- as.numeric(y[ord])
    ws <- as.numeric(w[ord])
    W <- sum(ws)
    Neff <- W^2 / sum(ws^2)
    mu <- sum(ws * ys) / W
    # Tie-averaged fractional rank matching Stata by y: egen total(w)
    g <- match(ys, unique(ys))
    gw <- tapply(ws, g, sum)
    gshare <- as.numeric(gw) / W
    gcum <- cumsum(gshare)
    frank <- gcum[g] - 0.5 * gshare[g]
    sbar <- 1 - frank
    pow1 <- sbar^(v - 1)
    pow2 <- sbar^(v - 2)
    mz <- sum(ws * pow1) / W
    G <- -v * sum(ws * ((ys / mu) - 1) * (pow1 - mz)) / W
    jterm <- cumsum((ws * ys * pow2) / W)
    rawif <- (ys * (1 - v * pow1) - v * (v - 1) * jterm - G * ys) / mu
    meanraw <- sum(ws * rawif) / W
    rif_sorted <- G + (rawif - meanraw)
    varif <- sum(ws * (rif_sorted - G)^2) / W
    se <- sqrt(varif / Neff)
    rif <- numeric(length(y))
    rif[ord] <- rif_sorted
    list(G = G, se = se, rif = rif)
  }

  o2 <- r_sgini(auto$price, rep(1, nrow(auto)), 2)
  o5 <- r_sgini(auto$price, auto$weight / 1000, 5)
  ols_r <- unname(coef(lm(o5$rif ~ auto$mpg + auto$foreign)))

  sg2_line <- grep("^SG2=", res$lines, value = TRUE)
  sg5_line <- grep("^SG5=", res$lines, value = TRUE)
  ols_line <- grep("^OLS=", res$lines, value = TRUE)
  m2 <- as.numeric(regmatches(sg2_line, gregexpr("-?[0-9]+\\.[0-9]+", sg2_line))[[1]])
  m5 <- as.numeric(regmatches(sg5_line, gregexpr("-?[0-9]+\\.[0-9]+", sg5_line))[[1]])
  mo <- as.numeric(strsplit(sub("^OLS=", "", ols_line), ",")[[1]])

  expect_equal(m2[1], o2$G, tolerance = 1e-8)
  expect_equal(m2[2], o2$se, tolerance = 1e-8)
  expect_equal(m5[1], o5$G, tolerance = 1e-8)
  expect_equal(m5[2], o5$se, tolerance = 1e-8)
  # Stata e(b) order is (mpg, foreign, _cons); R coef order is (_cons, mpg, foreign)
  expect_equal(mo, c(ols_r[2], ols_r[3], ols_r[1]), tolerance = 1e-8)
})

test_that("corpus: ericabooth/suppress passes all 11 synthetic disclosure-control tests", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "ericabooth-suppress-stata-public", "files")
  script <- file.path(proj, "test_suppress.do")
  skip_if_not(file.exists(script), "ericabooth-suppress-stata-public not present")

  workdir <- tempfile("dodo-suppress-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  # Skip only Test 2 (lines 87-113) which depends on unbundled nlsw88.dta
  src_lines <- readLines(script)
  synth_lines <- src_lines[-(87:113)]
  driver <- file.path(workdir, "run_suppress.do")
  writeLines(c('adopath ++ "."', synth_lines), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("ALL SUPPRESS TESTS PASSED", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: cic-kkranker Athey-Imbens Changes-in-Changes matches exact independent R oracle", {
  root <- repo_root()
  proj <- file.path(root, "corpus", "projects", "cic-kkranker", "files")
  ado <- file.path(proj, "cic.ado")
  skip_if_not(file.exists(ado), "cic-kkranker not present")

  workdir <- tempfile("dodo-cic-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  driver <- file.path(workdir, "run_cic.do")
  writeLines(c(
    'adopath ++ "."',
    "clear",
    "set obs 400",
    "gen int id = _n",
    "gen byte treat = (_n > 200)",
    "gen byte post = (mod(_n, 2) == 0)",
    "gen double u = (mod(_n * 73, 199) + 0.5) / 199",
    "gen double y = 10 + 4*u + 0.4*treat + 3.0*post + 2.5*treat*post",
    "cic continuous y treat post, vce(none) at(25 50 75)",
    "mat B = e(b)",
    'di "CIC=" %18.12f B[1,1] "," %18.12f B[1,2] "," %18.12f B[1,3] "," %18.12f B[1,4]',
    "cic all y treat post, vce(none) at(50) did",
    "mat BA = e(b)",
    'di "DID=" %18.12f BA[1,5] " QDID50=" %18.12f BA[1,6]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Independent R oracle for Athey & Imbens (2006) Equation 9 continuous CIC, DID, and QDID
  n <- 400L
  idx <- seq_len(n)
  treat <- as.integer(idx > 200L)
  post <- as.integer((idx %% 2L) == 0L)
  u <- ((idx * 73L) %% 199L + 0.5) / 199
  y <- 10 + 4 * u + 0.4 * treat + 3.0 * post + 2.5 * treat * post

  y00 <- sort(y[treat == 0 & post == 0])
  y01 <- sort(y[treat == 0 & post == 1])
  y10 <- sort(y[treat == 1 & post == 0])
  y11 <- sort(y[treat == 1 & post == 1])

  YS <- sort(unique(y))
  YS01 <- sort(unique(y01))
  ecdf_on <- function(sample, grid) sapply(grid, function(g) mean(sample <= g + 1e-12))
  F00 <- ecdf_on(y00, YS)
  F01 <- ecdf_on(y01, YS)
  F10 <- ecdf_on(y10, YS)
  F11 <- ecdf_on(y11, YS)
  cdf_at <- function(val, P, grid) {
    if (val < grid[1]) return(0)
    if (val >= grid[length(grid)]) return(1)
    P[sum(grid <= val + 1e-12)]
  }
  cdfinv_at <- function(p, P, grid) {
    hit <- which(P >= p - 1e-12)
    grid[if (length(hit) == 0L) length(grid) else hit[1]]
  }
  FCO <- sapply(YS01, function(yv) {
    f01y <- cdf_at(yv, F01, YS)
    f00inv <- cdfinv_at(f01y, F00, YS)
    cdf_at(f00inv, F10, YS)
  })
  FCO[length(FCO)] <- 1
  dF11 <- F11 - c(0, F11[-length(F11)])
  dFCO <- FCO - c(0, FCO[-length(FCO)])
  cic_mean_r <- sum(dF11 * YS) - sum(dFCO * YS01)
  qs <- c(0.25, 0.50, 0.75)
  cic_q_r <- sapply(qs, function(q) cdfinv_at(q, F11, YS) - cdfinv_at(q, FCO, YS01))
  did_r <- (mean(y11) - mean(y10)) - (mean(y01) - mean(y00))
  # Quantile DID (Athey & Imbens 2006): Q_11(q) - Q(Y_10 + E[Y_01] - E[Y_00])(q)
  emp_q <- function(v, p) v[floor(length(v) * p + 1 - 1e-12)]
  qdid50_r <- emp_q(y11, 0.5) - emp_q(sort(y10 + mean(y01) - mean(y00)), 0.5)

  cic_line <- grep("^CIC=", res$lines, value = TRUE)
  did_line <- grep("^DID=", res$lines, value = TRUE)
  cic_vals <- as.numeric(strsplit(sub("^CIC=", "", cic_line), ",")[[1]])
  did_vals <- as.numeric(regmatches(did_line, gregexpr("-?[0-9]+\\.[0-9]+", did_line))[[1]])

  expect_equal(cic_vals, c(cic_mean_r, cic_q_r), tolerance = 1e-8)
  expect_equal(did_vals[1], did_r, tolerance = 1e-10)
  expect_equal(did_vals[2], qdid50_r, tolerance = 1e-8)
})
