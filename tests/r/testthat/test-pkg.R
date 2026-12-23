run_dodo_raw <- function(args, workdir) {
  bin <- dodo_bin()
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(workdir)
  out <- suppressWarnings(system2(bin, args = args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  list(status = as.integer(status), output = paste(out, collapse = "\n"))
}

test_that("dodo pkg list, dodo pkg sync, and which load .ado packages as-is", {
  workdir <- tempfile("dodo-pkg-test-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  init_res <- run_dodo_raw(c("init", "--project", ".", "--name", "pkg_demo"), workdir)
  expect_identical(init_res$status, 0L, info = init_res$output)

  # Local community package with a real .ado file
  dir.create(file.path(workdir, "vendor", "mytools"), recursive = TRUE)
  writeLines(c(
    "program define mygreet",
    "  display \"hello from local package\"",
    "end"
  ), file.path(workdir, "vendor", "mytools", "mygreet.ado"))

  # Pre-synced SSC-style package under .dodo/packages/fake_ssc/f/
  dir.create(file.path(workdir, ".dodo", "packages", "fake_ssc", "f"), recursive = TRUE)
  writeLines(c(
    "program define fake_cmd",
    "  display \"hello from cached ssc package\"",
    "end"
  ), file.path(workdir, ".dodo", "packages", "fake_ssc", "f", "fake_cmd.ado"))
  writeLines("source=ssc\nfiles=1\n", file.path(workdir, ".dodo", "packages", "fake_ssc", ".synced"))

  writeLines(c(
    '[project]',
    'name = "pkg_demo"',
    'entrypoint = "do/main.do"',
    '',
    '[runtime]',
    'stata_version = "19"',
    '',
    '[packages]',
    'adopath = ["ado"]',
    '',
    '[[packages.community]]',
    'name = "mytools"',
    'source = "local"',
    'path = "vendor/mytools"',
    '',
    '[[packages.community]]',
    'name = "fake_ssc"',
    'source = "ssc"',
    '',
    '[[packages.community]]',
    'name = "disabled_pkg"',
    'source = "ssc"',
    'enabled = false'
  ), file.path(workdir, "dodo-config.toml"))

  list_res <- run_dodo_raw(c("pkg", "list"), workdir)
  expect_identical(list_res$status, 0L, info = list_res$output)
  expect_true(grepl("mytools", list_res$output, fixed = TRUE))
  expect_true(grepl("installed", list_res$output, fixed = TRUE))
  expect_true(grepl("fake_ssc", list_res$output, fixed = TRUE))
  expect_true(grepl("disabled", list_res$output, fixed = TRUE))

  sync_res <- run_dodo_raw(c("pkg", "sync"), workdir)
  expect_identical(sync_res$status, 0L, info = sync_res$output)
  expect_true(grepl("ok     mytools", sync_res$output, fixed = TRUE))
  expect_true(grepl("cached fake_ssc", sync_res$output, fixed = TRUE))
  expect_true(grepl("skip   disabled_pkg", sync_res$output, fixed = TRUE))

  writeLines(c(
    "capture which regress",
    "assert _rc == 0",
    "capture which mygreet",
    "assert _rc == 0",
    "capture which fake_cmd",
    "assert _rc == 0",
    "capture which esttab",
    "assert _rc != 0",
    "mygreet",
    "fake_cmd"
  ), file.path(workdir, "do", "main.do"))

  run_res <- run_dodo_raw(c("run"), workdir)
  expect_identical(run_res$status, 0L, info = run_res$output)
  expect_true(grepl("hello from local package", run_res$output, fixed = TRUE))
  expect_true(grepl("hello from cached ssc package", run_res$output, fixed = TRUE))
})

test_that("real unmodified SSC eststo.ado executes end-to-end when synced in .dodo/packages/estout", {
  root <- repo_root()
  estout_dir <- file.path(root, ".dodo", "packages", "estout")
  skip_if_not(dir.exists(estout_dir), ".dodo/packages/estout not synced locally")

  workdir <- tempfile("dodo-real-eststo-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  writeLines(c(
    '[project]',
    'name = "eststo_real"',
    'entrypoint = "test.do"',
    '',
    '[packages]',
    sprintf('adopath = ["%s"]', normalizePath(estout_dir, winslash = "/"))
  ), file.path(workdir, "dodo-config.toml"))

  writeLines(c(
    "clear all",
    "set obs 10",
    "gen double x = _n",
    "gen double z = mod(_n, 3)",
    "gen double y = 2 * x + 0.5 * z + 1",
    "capture which eststo",
    "assert _rc == 0",
    "eststo clear",
    "eststo m1: regress y x",
    "eststo m2: regress y x z",
    "eststo dir",
    "display \"ESTSTO_LIST: $eststo\"",
    "eststo drop m1",
    "display \"ESTSTO_AFTER_DROP: $eststo\""
  ), file.path(workdir, "test.do"))

  res <- run_dodo_raw(c("run"), workdir)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl("ESTSTO_LIST: m1 m2", res$output, fixed = TRUE))
  expect_true(grepl("(m1 dropped)", res$output, fixed = TRUE))
  expect_true(grepl("ESTSTO_AFTER_DROP: m2", res$output, fixed = TRUE))
})

test_that("real unmodified SSC esttab CSV format matches corpus econ-5213-project Stata output", {
  root <- repo_root()
  estout_dir <- file.path(root, ".dodo", "packages", "estout")
  corpus_csv <- file.path(root, "corpus", "projects", "econ-5213-project", "files", "output", "table3a_debt_use.csv")
  skip_if_not(dir.exists(estout_dir), ".dodo/packages/estout not synced locally")
  skip_if_not(file.exists(corpus_csv), "econ-5213-project table3a_debt_use.csv not present")

  workdir <- tempfile("dodo-esttab-csv-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  writeLines(c(
    '[project]',
    'name = "esttab_csv"',
    'entrypoint = "test.do"',
    '',
    '[packages]',
    sprintf('adopath = ["%s"]', normalizePath(estout_dir, winslash = "/"))
  ), file.path(workdir, "dodo-config.toml"))

  writeLines(c(
    "clear all",
    "set obs 20",
    "gen double x = _n",
    "gen double z = mod(_n, 3)",
    "gen double y = 1.5 + 2.0 * x - 0.5 * z + 0.1 * mod(_n, 5)",
    "eststo clear",
    "eststo m1: regress y x",
    "eststo m2: regress y x z",
    "esttab m1 m2 using \"out.csv\", replace se b(3) se(3) star(* 0.10 ** 0.05 *** 0.01)"
  ), file.path(workdir, "test.do"))

  res <- run_dodo_raw(c("run"), workdir)
  expect_identical(res$status, 0L, info = res$output)

  csv_all <- paste(readLines(file.path(workdir, "out.csv"), warn = FALSE), collapse = "\n")
  ref_lines <- readLines(corpus_csv, warn = FALSE)

  # Reference corpus econ-5213-project table3a_debt_use.csv uses esttab's Excel-safe `="..."` format
  expect_true(any(grepl('^="",="\\(1\\)",="\\(2\\)"', ref_lines)))

  # Independently verify exact coefficients, SEs, significance stars, and N against R lm()
  x <- 1:20
  z <- x %% 3
  y <- 1.5 + 2.0 * x - 0.5 * z + 0.1 * (x %% 5)
  s1 <- summary(lm(y ~ x))$coefficients
  s2 <- summary(lm(y ~ x + z))$coefficients

  expect_true(grepl(paste0(sprintf("%.3f", s1["x", "Estimate"]), "***"), csv_all, fixed = TRUE))
  expect_true(grepl(paste0(sprintf("%.3f", s2["x", "Estimate"]), "***"), csv_all, fixed = TRUE))
  expect_true(grepl(paste0(sprintf("%.3f", s2["z", "Estimate"]), "***"), csv_all, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", s1["x", "Std. Error"]), csv_all, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", s2["x", "Std. Error"]), csv_all, fixed = TRUE))
  expect_true(grepl(sprintf("(%.3f)", s2["z", "Std. Error"]), csv_all, fixed = TRUE))
  expect_true(grepl("20", csv_all, fixed = TRUE))
  expect_true(grepl('="Standard errors in parentheses"', csv_all, fixed = TRUE))
  expect_true(grepl('="* p<0.10, ** p<0.05, *** p<0.01"', csv_all, fixed = TRUE))
})

test_that("[P] matrix engine matches R matrix algebra and lm() e(b)/e(V) exactly", {
  workdir <- tempfile("dodo-matrix-test-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  script <- file.path(workdir, "matrix_test.do")
  writeLines(c(
    "clear all",
    "set obs 15",
    "gen double x = _n",
    "gen double z = mod(_n, 4)",
    "gen double y = 1.5 + 2.25 * x - 0.75 * z + 0.3 * mod(_n, 3)",
    "regress y x z",
    "matrix B = e(b)",
    "matrix V = e(V)",
    "matrix SE = vecdiag(V)",
    "assert rowsof(B) == 1",
    "assert colsof(B) == 3",
    "assert rowsof(V) == 3",
    "assert colsof(V) == 3",
    "assert colnumb(B, \"x\") == 1",
    "assert colnumb(B, \"z\") == 2",
    "assert colnumb(B, \"_cons\") == 3",
    "matrix Vinv = syminv(V)",
    "assert diag0cnt(Vinv) == 0",
    "matrix Id = V * Vinv",
    "matrix A = (1, 2 \\ 3, 4)",
    "matrix At = A'",
    "matrix rownames A = r1 r2",
    "matrix colnames A = c1 c2",
    "matrix C = (10 \\ 20)",
    "matrix rownames C = r2 r3",
    "matrix colnames C = c3",
    "mat_capp M : A C, miss(-99)",
    "assert rowsof(M) == 3",
    "assert colsof(M) == 3",
    "clear",
    "set obs 1",
    "gen double bx = B[1, 1]",
    "gen double bz = B[1, 2]",
    "gen double b0 = B[1, 3]",
    "gen double vx = SE[1, 1]",
    "gen double vz = SE[1, 2]",
    "gen double v0 = SE[1, 3]",
    "gen double id11 = Id[1, 1]",
    "gen double id12 = Id[1, 2]",
    "gen double at12 = At[1, 2]",
    "gen double m_r1_c3 = M[\"r1\", \"c3\"]",
    "gen double m_r2_c3 = M[\"r2\", \"c3\"]",
    "gen double m_r3_c1 = M[\"r3\", \"c1\"]",
    "gen double m_r3_c3 = M[\"r3\", \"c3\"]",
    "save \"mat_out.dta\", replace"
  ), script)

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(workdir, "mat_out.dta"))
  x <- 1:15
  z <- x %% 4
  y <- 1.5 + 2.25 * x - 0.75 * z + 0.3 * (x %% 3)
  fit <- lm(y ~ x + z)
  cc <- coef(fit)
  vv <- diag(vcov(fit))

  expect_equal(as.numeric(out$bx), unname(cc[["x"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$bz), unname(cc[["z"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$b0), unname(cc[["(Intercept)"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$vx), unname(vv[["x"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$vz), unname(vv[["z"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$v0), unname(vv[["(Intercept)"]]), tolerance = 1e-10)
  expect_equal(as.numeric(out$id11), 1.0, tolerance = 1e-9)
  expect_equal(as.numeric(out$id12), 0.0, tolerance = 1e-9)
  expect_equal(as.numeric(out$at12), 3.0, tolerance = 1e-12)
  expect_equal(as.numeric(out$m_r1_c3), -99.0, tolerance = 1e-12)
  expect_equal(as.numeric(out$m_r2_c3), 10.0, tolerance = 1e-12)
  expect_equal(as.numeric(out$m_r3_c1), -99.0, tolerance = 1e-12)
  expect_equal(as.numeric(out$m_r3_c3), 20.0, tolerance = 1e-12)
})

test_that("_pctile matches exact Stata percentiles and unlocks unmodified SSC winsor2.ado", {
  tmp <- tempfile("dodo-pctile-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "pctile.do")
  writeLines(c(
    'clear',
    'set obs 100',
    'gen x = _n',
    '_pctile x, percentiles(5 50 95)',
    'display "P5=" %12.4f r(r1) " P50=" %12.4f r(r2) " P95=" %12.4f r(r3)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("P5"), 5.5, tolerance = 1e-6)
  expect_equal(get_val("P50"), 50.5, tolerance = 1e-6)
  expect_equal(get_val("P95"), 95.5, tolerance = 1e-6)

  # If SSC winsor2 is synced locally in .dodo/packages/winsor2, execute it unmodified
  w2_dir <- file.path(repo_root(), ".dodo", "packages", "winsor2")
  if (dir.exists(w2_dir)) {
    cfg <- file.path(tmp, "dodo-config.toml")
    writeLines(c(
      '[project]',
      'name = "w2-test"',
      'entrypoint = "run_w2.do"',
      '[runtime]',
      'workdir = "."',
      '[packages]',
      sprintf('adopath = ["%s"]', w2_dir)
    ), cfg)
    s2 <- file.path(tmp, "run_w2.do")
    writeLines(c(
      'clear',
      'set obs 100',
      'gen x = _n',
      'replace x = 10000 in 100',
      'replace x = -5000 in 1',
      'winsor2 x, cuts(5 95) suffix(_w)',
      'summarize x_w',
      'display "W_MIN=" %12.4f r(min) " W_MAX=" %12.4f r(max)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE, extra_args = c("--config", shQuote(cfg)))
    expect_identical(r2$status, 0L, info = r2$output)
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("W_MIN"), 5.5, tolerance = 1e-6)
    expect_equal(gv2("W_MAX"), 95.5, tolerance = 1e-6)
  }
})

test_that("mark/markout/marksample and syntax int defaults unlock unmodified SSC distinct.ado", {
  tmp <- tempfile("dodo-mark-distinct-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  # Self-contained test for mark, markout, marksample, and syntax int defaults
  s1 <- file.path(tmp, "mark_test.do")
  writeLines(c(
    'clear',
    'set obs 6',
    'gen x = _n',
    'replace x = . in 3',
    'gen str5 s = "a"',
    'replace s = "" in 5',
    'program define mymark, rclass',
    '  syntax varlist [if] [in] [, MINimum(int -1)]',
    '  marksample touse',
    '  count if `touse\'',
    '  return scalar n_ok = r(N)',
    '  return scalar minval = `minimum\'',
    'end',
    'mymark x s if _n >= 2',
    'display "N_OK=" r(n_ok) " MINVAL=" r(minval)'
  ), s1)
  r1 <- run_dodo(s1, workdir = tmp, quiet = FALSE)
  expect_identical(r1$status, 0L, info = r1$output)
  out1 <- paste(r1$output, collapse = "\n")
  gv1 <- function(key) {
    m <- regmatches(out1, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out1))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  # obs 2..6 (5 obs), minus obs 3 (x=.) and obs 5 (s="") => 3 obs
  expect_equal(gv1("N_OK"), 3)
  expect_equal(gv1("MINVAL"), -1)

  # If SSC distinct is synced locally in .dodo/packages/distinct, execute it unmodified
  dist_dir <- file.path(repo_root(), ".dodo", "packages", "distinct")
  if (dir.exists(dist_dir)) {
    cfg <- file.path(tmp, "dodo-config.toml")
    writeLines(c(
      '[project]',
      'name = "distinct-test"',
      'entrypoint = "run_distinct.do"',
      '[runtime]',
      'workdir = "."',
      '[packages]',
      sprintf('adopath = ["%s"]', dist_dir)
    ), cfg)
    s2 <- file.path(tmp, "run_distinct.do")
    writeLines(c(
      'clear',
      'set obs 10',
      'gen x = mod(_n, 3)',
      'gen y = _n',
      'distinct x y',
      'display "D1_N=" r(N) " D1_ND=" r(ndistinct)',
      'distinct x y, joint',
      'display "D2_N=" r(N) " D2_ND=" r(ndistinct)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE, extra_args = c("--config", shQuote(cfg)))
    expect_identical(r2$status, 0L, info = r2$output)
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("D1_N"), 10)
    expect_equal(gv2("D1_ND"), 10)
    expect_equal(gv2("D2_N"), 10)
    expect_equal(gv2("D2_ND"), 10)
  }
})

test_that("unmodified SSC simsum.ado computes exact bias, empse, modelse, mse, rmse, and cover", {
  simsum_dir <- file.path(repo_root(), ".dodo", "packages", "simsum")
  skip_if_not(dir.exists(simsum_dir))

  tmp <- tempfile("dodo-simsum-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  set.seed(2025)
  b <- rnorm(50, mean = 1.05, sd = 0.2)
  se <- rep(0.2, 50)
  haven::write_dta(data.frame(b = b, se = se), file.path(tmp, "sim.dta"))

  cfg <- file.path(tmp, "dodo-config.toml")
  writeLines(c(
    '[project]',
    'name = "simsum-test"',
    'entrypoint = "run_simsum.do"',
    '[runtime]',
    'workdir = "."',
    '[packages]',
    sprintf('adopath = ["%s"]', simsum_dir)
  ), cfg)

  s <- file.path(tmp, "run_simsum.do")
  writeLines(c(
    'use sim.dta, clear',
    'simsum b, true(1) se(se) bias empse modelse mse rmse cover nomemcheck clear',
    'save simsum_out.dta, replace'
  ), s)

  r <- run_dodo(s, workdir = tmp, quiet = FALSE, extra_args = c("--config", shQuote(cfg)))
  expect_identical(r$status, 0L, info = r$output)

  out <- haven::read_dta(file.path(tmp, "simsum_out.dta"))
  get_pm <- function(code) {
    idx <- which(out$perfmeascode == code)
    expect_true(length(idx) == 1)
    as.numeric(out$b[idx])
  }
  # Exact closed-form formulas from Ian White's simsum (Stata Journal 2010):
  true_val <- 1.0
  expect_equal(get_pm("bias"), mean(b - true_val), tolerance = 1e-6)
  expect_equal(get_pm("empse"), sd(b), tolerance = 1e-6)
  expect_equal(get_pm("modelse"), sqrt(mean(se^2)), tolerance = 1e-6)
  expect_equal(get_pm("mse"), mean((b - true_val)^2), tolerance = 1e-6)
  expect_equal(get_pm("rmse"), sqrt(mean((b - true_val)^2)), tolerance = 1e-6)
  zcrit <- qnorm(0.975)
  cov_pct <- 100 * mean(abs(b - true_val) <= zcrit * se)
  expect_equal(get_pm("cover"), cov_pct, tolerance = 1e-4)
})
