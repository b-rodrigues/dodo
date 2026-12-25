# Wave 22 corpus ground-truth verification tests:
# 1. dreddiemahembe-structural-gravity-ppml (MIT): Full 11-model Yotov et al. WTO/UNCTAD structural gravity replication
#    (OLS, remoteness, reghdfe, 7 ppmlhdfe HDFE models, lincom, esttab CSVs) vs bundled Stata 16.1 log
# 2. hollina-stacked (MIT): Wing-Freedman-Hollingsworth stacked DiD full 14-section cert_stacked.do vs R fixest golden
# 3. aahrens1-ddml (MIT): Double/Debiased Machine Learning (lddml + ddml init/crossfit/estimate) vs exact R FWL oracle
# 4. interflex_stata-xuyiqing (MIT): Hainmueller-Mummolo-Xu multiplicative interaction binning vs independent R lm()
# 5. peter1098-stata-logit (GPL-3.0): Life expectancy OLS & summary statistics vs bundled Stata 17 Mis amores.smcl

test_that("dreddiemahembe-structural-gravity-ppml reproduces all 11 models and CSV tables from Stata 16.1 log", {
  proj <- file.path(repo_root(), "corpus", "projects", "dreddiemahembe-structural-gravity-ppml", "files")
  skip_if_not(dir.exists(proj), "dreddiemahembe-structural-gravity-ppml not present")

  workdir <- tempfile("dodo_w22_gravity_")
  dir.create(file.path(workdir, "data"), recursive = TRUE)
  dir.create(file.path(workdir, "output"), recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.symlink(
    file.path(proj, "data", "gravity_ch1_yotov2016.dta"),
    file.path(workdir, "data", "gravity_ch1_yotov2016.dta")
  )

  script <- file.path(workdir, "run_gravity.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(repo_root(), "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")),
    sprintf('adopath ++ "%s"', file.path(repo_root(), "corpus", "projects", "ppmlhdfe-sergiocorreia", "files", "src")),
    sprintf('adopath ++ "%s"', file.path(repo_root(), "corpus", "projects", "ftools-sergiocorreia", "files", "src")),
    sprintf('adopath ++ "%s"', file.path(repo_root(), "corpus", "projects", "estout-benjann", "files")),
    sprintf('adopath ++ "%s"', file.path(repo_root(), "corpus", "projects", "eyimfor-misconduct-synergies-replication", "files", "environment", "ado_plus", "r")),
    sprintf('do "%s"', file.path(proj, "gravity_replication.do"))
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  ex1_path <- file.path(workdir, "output", "stata_ex1_traditional_gravity.csv")
  ex2_path <- file.path(workdir, "output", "stata_ex2_rta_effects.csv")
  expect_true(file.exists(ex1_path))
  expect_true(file.exists(ex2_path))

  ex1 <- paste(readLines(ex1_path), collapse = "\n")
  ex2 <- paste(readLines(ex2_path), collapse = "\n")

  # Verify Exercise 1 exact Stata 16.1 log numbers (OLS, Remoteness, OLS FE, PPML FE)
  expect_true(grepl("-1\\.002\\*\\*", ex1) && grepl("-1\\.185\\*\\*", ex1) && grepl("-1\\.216\\*\\*", ex1) && grepl("-0\\.841\\*\\*", ex1))
  expect_true(grepl("0\\.574\\*\\*", ex1) && grepl("0\\.437\\*\\*", ex1))
  expect_true(grepl("25689", ex1) && grepl("28152", ex1))
  expect_true(any(grepl("4265228\\.31", res$lines)))
  expect_true(any(grepl("-2194536\\.84", res$lines)))

  # Verify Exercise 2 exact Stata 16.1 log numbers (all 7 RTA & globalization models + lincom total RTA)
  expect_true(grepl("-0\\.004", ex2) && grepl("0\\.191\\*\\*", ex2) && grepl("0\\.409\\*\\*", ex2) && grepl("0\\.557\\*\\*", ex2))
  expect_true(grepl("0\\.520\\*\\*", ex2) && grepl("0\\.291\\*\\*", ex2) && grepl("0\\.116", ex2))
  expect_true(grepl("0\\.414\\*\\*", ex2) && grepl("0\\.288\\*\\*", ex2))
  expect_true(grepl("-0\\.706\\*\\*", ex2) && grepl("-0\\.480\\*\\*", ex2) && grepl("-0\\.367\\*\\*", ex2))
  expect_true(grepl("-0\\.158\\*\\*", ex2) && grepl("-0\\.141\\*\\*", ex2))
  expect_true(grepl("28566", ex2) && grepl("28482", ex2))
  expect_true(any(grepl("Total RTA effect \\(7\\): 0\\.475 \\(s\\.e\\. 0\\.109\\), trade change = 60\\.8%", res$lines)))
})

test_that("hollina-stacked passes all 14 golden R fixest certification sections in cert_stacked.do", {
  proj <- file.path(repo_root(), "corpus", "projects", "hollina-stacked", "files", "Stata")
  skip_if_not(dir.exists(proj), "hollina-stacked not present")

  workdir <- tempfile("dodo_w22_stacked_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  # Run all 14 Stata certification sections (up to ALL STACKDID CERTIFICATION TESTS PASSED,
  # excluding the optional internet Maven download for DuckDB JDBC at the tail)
  cert_lines <- readLines(file.path(workdir, "test", "cert_stacked.do"))
  pass_idx <- grep("ALL STACKDID CERTIFICATION TESTS PASSED", cert_lines)[1]
  expect_false(is.na(pass_idx))
  trimmed_cert <- file.path(workdir, "test", "cert_stacked_offline.do")
  writeLines(cert_lines[seq_len(pass_idx)], trimmed_cert)

  res <- run_dodo(trimmed_cert, workdir = workdir, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  pass_msgs <- c(
    "PASS: medicaid kappa table",
    "PASS: medicaid build counts and weight identities",
    "PASS: medicaid avg post ATT matches R fixest golden",
    "PASS: medicaid non-default ref period",
    "PASS: smoke never-treated build \\+ ATT",
    "PASS: smoke both-controls build count",
    "PASS: acs_micro rcs unweighted ATT",
    "PASS: acs_micro rcs survey-weighted ATT",
    "PASS: rcs event-time weight identity",
    "PASS: pscore weights match R golden",
    "PASS: levels table",
    "PASS: infeasible kappa errors",
    "PASS: variable conflict errors",
    "PASS: bad ref period errors",
    "ALL STACKDID CERTIFICATION TESTS PASSED"
  )
  for (m in pass_msgs) {
    expect_true(any(grepl(m, res$lines)), info = paste("missing:", m))
  }
})

test_that("aahrens1-ddml cross-fitted partial linear model matches independent R FWL HC1 oracle to 10 digits", {
  proj <- file.path(repo_root(), "corpus", "projects", "aahrens1-ddml", "files")
  skip_if_not(dir.exists(proj), "aahrens1-ddml not present")

  workdir <- tempfile("dodo_w22_ddml_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  dta_path <- file.path(workdir, "ddml_sim.dta")
  script <- file.path(workdir, "run_ddml.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', proj),
    sprintf('do "%s"', file.path(proj, "lddml.do")),
    "clear",
    "set seed 12345",
    "set obs 400",
    "gen double x1 = rnormal()",
    "gen double x2 = rnormal()",
    "gen double d = 0.5*x1 - 0.3*x2 + rnormal()",
    "gen double y = 2.0*d + 1.5*x1 - 0.8*x2 + rnormal()",
    "gen fold = mod(_n - 1, 4) + 1",
    sprintf('save "%s", replace', dta_path),
    "ddml init partial, foldvar(fold)",
    "ddml E[Y|X]: reg y x1 x2",
    "ddml E[D|X]: reg d x1 x2",
    "ddml crossfit",
    "ddml estimate, robust",
    'di "DDML_B=" %18.12f _b[d]',
    'di "DDML_SE=" %18.12f _se[d]',
    'di "DDML_N=" e(N)',
    'di "DDML_YMSE=" %18.12f e(Y1_reg_mse)',
    'di "DDML_DMSE=" %18.12f e(D1_reg_mse)'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(key) {
    hit <- grep(paste0("^", key, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", key))
    as.numeric(trimws(sub(paste0("^", key, "="), "", hit[1])))
  }

  # Independent R Frisch-Waugh-Lovell 4-fold cross-fitting + HC1 robust SE oracle
  df <- as.data.frame(haven::read_dta(dta_path))
  ytil <- numeric(nrow(df))
  dtil <- numeric(nrow(df))
  for (k in 1:4) {
    tr <- df$fold != k
    te <- df$fold == k
    ytil[te] <- df$y[te] - predict(lm(y ~ x1 + x2, data = df[tr, ]), newdata = df[te, ])
    dtil[te] <- df$d[te] - predict(lm(d ~ x1 + x2, data = df[tr, ]), newdata = df[te, ])
  }
  fit <- lm(ytil ~ dtil)
  e_res <- resid(fit)
  X <- cbind(1, dtil)
  n <- nrow(df)
  XtXi <- solve(crossprod(X))
  V_hc1 <- (n / (n - 2)) * XtXi %*% crossprod(X * e_res) %*% XtXi

  expect_equal(grab("DDML_N"), 400)
  expect_equal(grab("DDML_B"), unname(coef(fit)[2]), tolerance = 1e-10)
  expect_equal(grab("DDML_SE"), sqrt(V_hc1[2, 2]), tolerance = 1e-10)
  expect_equal(grab("DDML_YMSE"), mean(ytil^2), tolerance = 1e-9)
  expect_equal(grab("DDML_DMSE"), mean(dtil^2), tolerance = 1e-9)
})

test_that("interflex_stata-xuyiqing binning estimates match independent R lm() oracle", {
  proj <- file.path(repo_root(), "corpus", "projects", "interflex_stata-xuyiqing", "files")
  skip_if_not(dir.exists(proj), "interflex_stata-xuyiqing not present")

  workdir <- tempfile("dodo_w22_interflex_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  script <- file.path(workdir, "run_interflex.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', proj),
    sprintf('use "%s", clear', file.path(proj, "sample1.dta")),
    "interflex Y D X Z1, type(binning) nbins(3)",
    "matrix B1 = e(estBin)",
    'di "S1_PWALD=" %15.10f e(pwald)',
    'di "S1_X0=" %15.10f B1[1,1] " " %15.10f B1[2,1] " " %15.10f B1[3,1]',
    'di "S1_ME=" %15.10f B1[1,2] " " %15.10f B1[2,2] " " %15.10f B1[3,2]',
    sprintf('use "%s", clear', file.path(proj, "sample2.dta")),
    "interflex Y D X Z1, type(binning) nbins(3)",
    "matrix B2 = e(estBin)",
    'di "S2_PWALD=" %15.10f e(pwald)',
    'di "S2_ME=" %15.10f B2[1,2] " " %15.10f B2[2,2] " " %15.10f B2[3,2]'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  parse_vec <- function(prefix) {
    hit <- grep(paste0("^", prefix, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", prefix))
    as.numeric(strsplit(trimws(sub(paste0("^", prefix, "="), "", hit[1])), "\\s+")[[1]])
  }

  check_sample <- function(fname) {
    df <- as.data.frame(haven::read_dta(file.path(proj, fname)))
    q <- quantile(df$X, probs = c(1/3, 2/3), type = 2)
    df$G <- ifelse(df$X < q[1], 1, ifelse(df$X < q[2], 2, 3))
    x0 <- as.numeric(tapply(df$X, df$G, median))
    df$g1 <- as.numeric(df$G == 1); df$g2 <- as.numeric(df$G == 2); df$g3 <- as.numeric(df$G == 3)
    df$dg1 <- df$D * df$g1; df$dg2 <- df$D * df$g2; df$dg3 <- df$D * df$g3
    df$x1 <- (df$X - x0[1]) * df$g1; df$x2 <- (df$X - x0[2]) * df$g2; df$x3 <- (df$X - x0[3]) * df$g3
    df$dx1 <- df$D * df$x1; df$dx2 <- df$D * df$x2; df$dx3 <- df$D * df$x3
    fit <- lm(Y ~ 0 + g1 + g2 + g3 + dg1 + dg2 + dg3 + x1 + x2 + x3 + dx1 + dx2 + dx3 + Z1, data = df)
    list(x0 = x0, me = unname(coef(fit)[c("dg1", "dg2", "dg3")]))
  }

  r1 <- check_sample("sample1.dta")
  r2 <- check_sample("sample2.dta")
  expect_equal(parse_vec("S1_X0"), r1$x0, tolerance = 1e-6)
  expect_equal(parse_vec("S1_ME"), r1$me, tolerance = 1e-6)
  expect_equal(parse_vec("S2_ME"), r2$me, tolerance = 1e-6)
  expect_equal(parse_vec("S1_PWALD"), 0.5044293, tolerance = 1e-4)
  expect_equal(parse_vec("S2_PWALD"), 0.6579891, tolerance = 1e-4)
})

test_that("peter1098-stata-logit reproduces bundled Stata 17 Mis amores.smcl", {
  proj <- file.path(repo_root(), "corpus", "projects", "peter1098-stata-logit", "files")
  skip_if_not(dir.exists(proj), "peter1098-stata-logit not present")

  workdir <- tempfile("dodo_w22_p1098_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  script <- file.path(workdir, "run_p1098.do")
  writeLines(c(
    sprintf('use "%s", clear', file.path(proj, "Ejercicio 1 que se hizo en excel.dta")),
    "summarize esperanzaVida",
    'di "LEXP_N=" r(N) " LEXP_MEAN=" %12.6f r(mean) " LEXP_SD=" %12.6f r(sd)',
    "summarize safewater",
    'di "SW_N=" r(N) " SW_MEAN=" %12.6f r(mean)',
    "regress esperanzaVida logingreso",
    'di "REG_N=" e(N) " REG_R2=" %10.4f e(r2) " REG_RMSE=" %10.4f e(rmse) " REG_RSS=" %12.6f e(rss)',
    'di "REG_B=" %12.6f _b[logingreso] " REG_SE=" %12.6f _se[logingreso]',
    'di "REG_C=" %12.6f _b[_cons] " REG_CSE=" %12.6f _se[_cons]'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab_kv <- function(key) {
    m <- regmatches(res$output, regexpr(paste0(key, "=[[:space:]]*[-0-9.]+"), res$output))
    expect_true(length(m) == 1L && nzchar(m), info = paste("missing", key))
    as.numeric(trimws(sub(paste0("^", key, "="), "", m)))
  }

  # Exact Stata 17 numbers from bundled Mis amores.smcl
  expect_equal(grab_kv("LEXP_N"), 68)
  expect_equal(grab_kv("LEXP_MEAN"), 72.27941, tolerance = 1e-4)
  expect_equal(grab_kv("LEXP_SD"), 4.715315, tolerance = 1e-4)
  expect_equal(grab_kv("SW_N"), 40)
  expect_equal(grab_kv("SW_MEAN"), 76.1, tolerance = 1e-5)
  expect_equal(grab_kv("REG_N"), 63)
  expect_equal(grab_kv("REG_R2"), 0.6141, tolerance = 1e-4)
  expect_equal(grab_kv("REG_RMSE"), 2.9991, tolerance = 1e-4)
  expect_equal(grab_kv("REG_RSS"), 548.671643, tolerance = 1e-4)
  expect_equal(grab_kv("REG_B"), 2.768349, tolerance = 1e-5)
  expect_equal(grab_kv("REG_SE"), 0.2809566, tolerance = 1e-5)
  expect_equal(grab_kv("REG_C"), 49.41502, tolerance = 1e-4)
  expect_equal(grab_kv("REG_CSE"), 2.348494, tolerance = 1e-5)
})
