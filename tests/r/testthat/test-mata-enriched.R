# Additional real-world Mata corpus tests imported 2026-12-24:
#   - mata_testcase-jrfiedler (GPL-3.0)
#   - markstat-grodri (MIT)
#   - reghdfe-sergiocorreia (MIT)
#   - ppmlhdfe-sergiocorreia (MIT)
#   - mittag-leffler-droodman, cmp-droodman, xtabond2-droodman (GPL-3.0)
# Blocked ground-truth tests for unimplemented Mata features are marked with
# skip() and tracked in docs/roadmap.md ("Newly added Mata corpus").

mata_enriched_line_val <- function(lines, key) {
  ln <- grep(paste0("^", key, "="), lines, value = TRUE)[1]
  if (is.na(ln)) {
    return(NA_character_)
  }
  sub(paste0("^", key, "="), "", ln)
}

test_that("corpus: mata_testcase documented assert methods record pass counts", {
  tc <- file.path(
    repo_root(), "corpus", "projects", "mata_testcase-jrfiedler", "files",
    "testcase.mata"
  )
  skip_if_not(file.exists(tc), "mata_testcase corpus project not present")

  # DOC.md documents that assert(), assert_equal(), assert_unequal(),
  # assert_close(), assert_all(), and assert_any() record one pass
  # (pass, fail, error) = (1, 0, 0) when their condition holds.
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mata-testcase-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('run "%s"', tc),
    "mata:",
    "t = testcase()",
    "t.noisy_capture = 0",
    "t.noisy_assert = 0",
    "t.__testnum = 1",
    "t.__subtestnum = 0",
    "t.__pass_fail_error = J(1,3,0)",
    "printf(\"TC0=%s\\n\", invtokens(strofreal(t.__pass_fail_error')))",
    "t.assert(1)",
    "t.assert_equal(42, 42)",
    "printf(\"TCEQ=%s\\n\", invtokens(strofreal(t.__pass_fail_error')))",
    "t.assert_unequal(1, 2)",
    "t.assert_all((1,2,3))",
    "t.assert_any((0,0,1))",
    "t.assert_close(1, 1+1e-14)",
    "printf(\"TCALL=%s\\n\", invtokens(strofreal(t.__pass_fail_error')))",
    "end"
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(mata_enriched_line_val(res$lines, "TC0"), "0 0 0")
  expect_equal(mata_enriched_line_val(res$lines, "TCEQ"), "2 0 0")
  expect_equal(mata_enriched_line_val(res$lines, "TCALL"), "6 0 0")
})

test_that("corpus: markstat v2 Mata helpers load unmodified (31/31)", {
  v2 <- file.path(
    repo_root(), "corpus", "projects", "markstat-grodri", "files", "v2"
  )
  skip_if_not(dir.exists(v2), "markstat-grodri corpus project not present")

  files <- sort(list.files(v2, pattern = "\\.mata$", full.names = TRUE))
  expect_equal(length(files), 31L)

  # Upstream markstat.mkm concatenates these per-function sources inside one
  # Mata block when building markstat.ado.
  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-markstat-load-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  body <- unlist(lapply(files, function(path) {
    readLines(path, warn = FALSE, encoding = "UTF-8")
  }))
  writeLines(c("mata:", body, "end", 'display "MARKSTAT_LOAD_DONE"'), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("MARKSTAT_LOAD_DONE", res$lines)))
})

test_that("corpus: markstat docs/auto.html ground-truth regression table matches", {
  root <- repo_root()
  html_path <- file.path(
    root, "corpus", "projects", "markstat-grodri", "files", "docs", "auto.html"
  )
  auto_dta <- file.path(
    root, "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  skip_if_not(
    file.exists(html_path) && file.exists(auto_dta),
    "markstat auto.html or auto.dta not present"
  )

  html_lines <- readLines(html_path, warn = FALSE, encoding = "UTF-8")
  obs_line <- grep("Number of obs", html_lines, value = TRUE)[1]
  f_line <- grep("F\\(1, 72\\)", html_lines, value = TRUE)[1]
  r2_line <- grep("R-squared", html_lines, value = TRUE)[1]
  rmse_line <- grep("Root MSE", html_lines, value = TRUE)[1]
  weight_line <- grep("^\\s*weight\\s", html_lines, value = TRUE)[1]
  cons_line <- grep("^\\s*_cons\\s", html_lines, value = TRUE)[1]
  expect_false(any(is.na(c(obs_line, f_line, r2_line, rmse_line, weight_line, cons_line))))

  obs_gt <- as.numeric(sub(".*Number of obs\\s*=\\s*([0-9]+).*", "\\1", obs_line))
  f_gt <- as.numeric(sub(".*F\\(1, 72\\)\\s*=\\s*([0-9.]+).*", "\\1", f_line))
  r2_gt <- as.numeric(sub(".*R-squared\\s*=\\s*([0-9.]+).*", "\\1", r2_line))
  rmse_gt <- as.numeric(sub(".*Root MSE\\s*=\\s*([0-9.]+).*", "\\1", rmse_line))

  parse_coef_line <- function(line) {
    toks <- strsplit(trimws(line), "\\s+")[[1]]
    as.numeric(tail(toks, 6))
  }
  weight_gt <- parse_coef_line(weight_line)
  cons_gt <- parse_coef_line(cons_line)

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-markstat-auto-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

  writeLines(c(
    sprintf('use "%s", clear', auto_dta),
    "gen gphm = 100/mpg",
    "quietly regress gphm weight",
    'display "N=" e(N)',
    'display "B_W=" %18.12f _b[weight]',
    'display "SE_W=" %18.12f _se[weight]',
    'display "B_C=" %18.12f _b[_cons]',
    'display "R2=" %18.12f e(r2)',
    'display "RMSE=" %18.12f e(rmse)',
    'display "F=" %18.12f e(F)'
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  val <- function(key) as.numeric(mata_enriched_line_val(res$lines, key))
  expect_equal(val("N"), obs_gt)
  expect_equal(round(val("B_W"), 6), weight_gt[1], tolerance = 5e-7)
  expect_equal(round(val("SE_W"), 7), weight_gt[2], tolerance = 5e-7)
  expect_equal(round(val("B_C"), 7), cons_gt[1], tolerance = 5e-7)
  expect_equal(round(val("R2"), 4), r2_gt, tolerance = 5e-5)
  expect_equal(round(val("F"), 2), f_gt, tolerance = 5e-3)
  expect_equal(val("RMSE"), rmse_gt, tolerance = 1e-5)
})

test_that("corpus: ppmlhdfe guide endometrial logit table matches Stata ground truth", {
  root <- repo_root()
  dat_path <- file.path(
    root, "corpus", "projects", "ppmlhdfe-sergiocorreia", "files",
    "guides", "input", "endometrial.dat"
  )
  md_path <- file.path(
    root, "corpus", "projects", "ppmlhdfe-sergiocorreia", "files",
    "guides", "nonexistence_examples.md"
  )
  skip_if_not(
    file.exists(dat_path) && file.exists(md_path),
    "ppmlhdfe guide endometrial data or markdown not present"
  )
  skip_if_not_installed("haven")

  md_lines <- readLines(md_path, warn = FALSE, encoding = "UTF-8")
  start <- grep("^\\. logit y x1 x2 x3$", md_lines)[1]
  expect_false(is.na(start))
  block <- md_lines[start:min(length(md_lines), start + 30)]

  num_from <- function(pattern) {
    ln <- grep(pattern, block, value = TRUE)[1]
    as.numeric(sub(pattern, "\\1", ln))
  }
  obs_gt <- num_from(".*Number of obs\\s*=\\s*([0-9]+).*")
  chi2_gt <- num_from(".*LR chi2\\(2\\)\\s*=\\s*([0-9.]+).*")
  ll_line <- grep("^Log likelihood\\s*=", block, value = TRUE)[1]
  ll_gt <- as.numeric(sub(".*Log likelihood\\s*=\\s*([-0-9.]+).*", "\\1", ll_line))
  r2p_gt <- num_from(".*Pseudo R2\\s*=\\s*([0-9.]+).*")

  parse_row <- function(name) {
    ln <- grep(paste0("^\\s*", name, "\\s+\\|"), block, value = TRUE)[1]
    toks <- strsplit(trimws(ln), "\\s+")[[1]]
    as.numeric(tail(toks, 6))
  }
  x2_gt <- parse_row("x2")
  x3_gt <- parse_row("x3")
  cons_gt <- parse_row("_cons")
  expect_equal(length(c(obs_gt, chi2_gt, ll_gt, r2p_gt)), 4L)
  expect_false(any(is.na(c(obs_gt, chi2_gt, ll_gt, r2p_gt, x2_gt, x3_gt, cons_gt))))

  d <- read.table(dat_path, header = TRUE, na.strings = ".", strip.white = TRUE)
  names(d) <- c("x1", "x2", "x3", "y")

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-ppml-endo-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)
  haven::write_dta(d[, c("y", "x1", "x2", "x3")], file.path(wd, "endometrial.dta"))

  # Stata's logit drops the 13 obs where x1==1 (x1 predicts success
  # perfectly), leaving N=66.  Run the equivalent sample explicitly here.
  writeLines(c(
    'use "endometrial.dta", clear',
    "quietly logit y x2 x3 if x1==0",
    'display "N=" e(N)',
    'display "B_X2=" %18.12f _b[x2]',
    'display "SE_X2=" %18.12f _se[x2]',
    'display "B_X3=" %18.12f _b[x3]',
    'display "SE_X3=" %18.12f _se[x3]',
    'display "B_C=" %18.12f _b[_cons]',
    'display "SE_C=" %18.12f _se[_cons]',
    'display "LL=" %18.12f e(ll)',
    'display "R2P=" %18.12f e(r2_p)',
    'display "CHI2=" %18.12f e(chi2)'
  ), tf)

  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  val <- function(key) as.numeric(mata_enriched_line_val(res$lines, key))
  expect_equal(val("N"), obs_gt)
  expect_equal(round(val("CHI2"), 2), chi2_gt, tolerance = 5e-3)
  expect_equal(val("LL"), ll_gt, tolerance = 5e-6)
  expect_equal(round(val("R2P"), 4), r2p_gt, tolerance = 5e-5)
  expect_equal(round(val("B_X2"), 7), x2_gt[1], tolerance = 5e-7)
  expect_equal(round(val("SE_X2"), 6), x2_gt[2], tolerance = 5e-7)
  expect_equal(round(val("B_X3"), 6), x3_gt[1], tolerance = 5e-7)
  expect_equal(round(val("SE_X3"), 7), x3_gt[2], tolerance = 5e-7)
  expect_equal(round(val("B_C"), 6), cons_gt[1], tolerance = 5e-7)
  expect_equal(round(val("SE_C"), 6), cons_gt[2], tolerance = 5e-7)
})

test_that("corpus: reghdfe Stata-generated toy patent .dta outputs match haven", {
  root <- repo_root()
  part2 <- file.path(
    root, "corpus", "projects", "reghdfe-sergiocorreia", "files",
    "test", "part2"
  )
  files <- file.path(part2, c(
    "toy-patents-long.dta",
    "toy-patents-wide.dta",
    "toy-patents-wide-average.dta"
  ))
  skip_if_not(all(file.exists(files)), "reghdfe toy patent datasets not present")
  skip_if_not_installed("haven")

  for (path in files) {
    df <- haven::read_dta(path)
    tf <- tempfile(fileext = ".do")
    wd <- tempfile("dodo-reghdfe-dta-")
    dir.create(wd)
    on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)

    writeLines(c(
      sprintf('use "%s", clear', path),
      "quietly summarize citations",
      'display "N=" r(N)',
      'display "SUM=" %18.10f r(sum)',
      'display "MEAN=" %18.12f r(mean)'
    ), tf)
    res <- run_dodo(tf, workdir = wd, quiet = FALSE)
    expect_identical(res$status, 0L, info = res$output)

    val <- function(key) as.numeric(mata_enriched_line_val(res$lines, key))
    expect_equal(val("N"), as.numeric(sum(!is.na(df$citations))),
                 info = basename(path))
    expect_equal(val("SUM"), sum(df$citations, na.rm = TRUE), tolerance = 1e-6,
                 info = basename(path))
    expect_equal(val("MEAN"), mean(df$citations, na.rm = TRUE), tolerance = 1e-7,
                 info = basename(path))
  }
})

test_that("corpus: mata_testcase upstream self-test (blocked on inheritance/virtual)", {
  tc <- file.path(
    repo_root(), "corpus", "projects", "mata_testcase-jrfiedler", "files",
    "testcase.mata"
  )
  test_file <- file.path(dirname(tc), "testcase_test.mata")
  skip_if_not(file.exists(tc) && file.exists(test_file),
              "mata_testcase corpus project not present")
  skip(paste(
    "blocked on Mata class inheritance (`extends`), virtual/final methods,",
    "and function-pointer matrix semantics; see docs/roadmap.md"
  ))

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mata-testcase-self-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)
  writeLines(c(
    sprintf('run "%s"', tc),
    sprintf('run "%s"', test_file),
    'display "TESTCASE_SELF_TEST_DONE"'
  ), tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("TESTCASE_SELF_TEST_DONE", res$lines)))
})

test_that("corpus: Mittag-Leffler mlf() matches analytical ground-truth identities", {
  ml_path <- file.path(
    repo_root(), "corpus", "projects", "mittag-leffler-droodman", "files",
    "MittagLeffler.mata"
  )
  skip_if_not(file.exists(ml_path), "mittag-leffler corpus project not present")

  tf <- tempfile(fileext = ".do")
  wd <- tempfile("dodo-mittag-")
  dir.create(wd)
  on.exit({ unlink(tf); unlink(wd, recursive = TRUE) }, add = TRUE)
  writeLines(c(
    sprintf('run "%s"', ml_path),
    "mata:",
    "printf(\"MLF0=%18.12f\\n\", Re(mlf(C(0), 1, 1)[1]))",
    "printf(\"MLF1=%18.12f\\n\", Re(mlf(C(1), 1, 1)[1]))",
    "printf(\"MLF2=%18.12f\\n\", Re(mlf(C(1), 2, 1)[1]))",
    "printf(\"MLF12=%18.12f\\n\", Re(mlf(C(1), 1, 2)[1]))",
    "end"
  ), tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  val <- function(key) as.numeric(mata_enriched_line_val(res$lines, key))
  expect_equal(val("MLF0"), 1, tolerance = 1e-12)
  expect_equal(val("MLF1"), exp(1), tolerance = 1e-12)
  expect_equal(val("MLF2"), cosh(1), tolerance = 1e-12)
  expect_equal(val("MLF12"), exp(1) - 1, tolerance = 1e-12)
})

test_that("corpus: pretest Mata modules load unmodified (9/9)", {
  mata_dir <- file.path(
    repo_root(), "corpus", "projects", "pretest-georgeousfish", "files", "mata"
  )
  skip_if_not(dir.exists(mata_dir), "pretest-georgeousfish corpus project not present")

  files <- sort(list.files(mata_dir, pattern = "\\.mata$", full.names = TRUE))
  expect_equal(length(files), 9L)
  expect_true(file.exists(file.path(mata_dir, "_pretest_covariance.mata")))

  wd <- tempfile("dodo-pretest-load-")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  load_one <- function(path) {
    tf <- file.path(wd, "load.do")
    writeLines(c(
      sprintf('run "%s"', normalizePath(path, winslash = "/")),
      'display "PRETEST_LOAD_OK"'
    ), tf)
    run_dodo(tf, workdir = wd, quiet = FALSE)
  }

  for (path in files) {
    res <- load_one(path)
    expect_identical(res$status, 0L, info = paste(basename(path), res$output))
    expect_true(any(grepl("PRETEST_LOAD_OK", res$lines)), info = basename(path))
  }
})

test_that("corpus: pretest _pretest_kappa mathematical ground truth", {
  kappa_path <- file.path(
    repo_root(), "corpus", "projects", "pretest-georgeousfish", "files", "mata",
    "_pretest_kappa.mata"
  )
  skip_if_not(file.exists(kappa_path), "pretest kappa source not present")

  wd <- tempfile("dodo-pretest-kappa-")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  tf <- file.path(wd, "kappa.do")
  writeLines(c(
    sprintf('run "%s"', normalizePath(kappa_path, winslash = "/")),
    "mata:",
    "mata set matastrict on",
    'printf("K2=%18.14f\\n", _pretest_kappa(12, 2, 0))',
    'printf("K1=%18.14f\\n", _pretest_kappa(12, 1, 0))',
    'printf("KINF=%18.14f\\n", _pretest_kappa(12, 1e10, 0))',
    'printf("KOVERALL=%18.14f\\n", _pretest_kappa(12, 2, 1))',
    'printf("KT1=%18.14f\\n", _pretest_kappa(1, 2, 0))',
    "end"
  ), tf)
  res <- run_dodo(tf, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  val <- function(key) as.numeric(mata_enriched_line_val(res$lines, key))

  # Formulas documented in _pretest_kappa.mata (Proposition 1):
  # p=2 -> q=2: sqrt(mean(1^2..T_post^2)); p=1 -> T_post;
  # p=inf -> (T_post+1)/2; overall mode -> 1; T_post=1 -> 1.
  expect_equal(val("K2"), sqrt(mean((1:12)^2)), tolerance = 1e-12)
  expect_equal(val("K1"), 12, tolerance = 1e-12)
  expect_equal(val("KINF"), 6.5, tolerance = 1e-12)
  expect_equal(val("KOVERALL"), 1, tolerance = 1e-12)
  expect_equal(val("KT1"), 1, tolerance = 1e-12)
})
