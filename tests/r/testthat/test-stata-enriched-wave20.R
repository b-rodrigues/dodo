# Wave 20: end-to-end verification of 5 open-licensed Stata/Mata packages and
# empirical projects — seqtte-remlapmot, kkranker-dtalink,
# leonardomichi-brca-cox-stata, jespernwulff-powerape-stata, and
# matthieugomez-regife — verified against bundled Stata logs, analytical
# triple-binomial power enumeration, and R SVD ground truth.

w20_copy <- function(src, dst) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(src, full.names = TRUE), dst, recursive = TRUE)
}

w20_num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, "=([-0-9.eE]+)"), out))
  as.numeric(sub(paste0("^", key, "="), "", m))
}

test_that("wave20 seqtte-remlapmot full 28-test cscript passes end-to-end", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "seqtte-remlapmot", "files")
  skip_if_not(dir.exists(src), "seqtte-remlapmot corpus project not present")

  td <- tempfile("dodo-w20-seqtte-")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  w20_copy(src, td)

  wrapper <- file.path(td, "cscripts", "run_seqtte.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', td),
    'do "seqtte.do"'
  ), wrapper)

  res <- run_dodo(
    wrapper,
    workdir = file.path(td, "cscripts"),
    quiet = FALSE,
    extra_args = c("--allow-gui-noop")
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(grepl("seqtte cscript passed", res$output, fixed = TRUE))
  expect_true(grepl("Bootstrap complete: 20/20 replicates succeeded", res$output, fixed = TRUE))
})

test_that("wave20 kkranker-dtalink matches bundled Stata dtalink_example.log", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "kkranker-dtalink", "files")
  skip_if_not(dir.exists(src), "kkranker-dtalink corpus project not present")

  td <- tempfile("dodo-w20-dtalink-")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  w20_copy(src, td)

  # Run lines 1..304 (all baseball dedup/merge/bestmatch/combinesets/ties/using/block/calcweights
  # examples + birth-certificate EM training and assertion trueID[_n]==trueID[_N]).
  orig_lines <- readLines(file.path(td, "dtalink_example.do"), warn = FALSE)
  part1 <- file.path(td, "dtalink_part1.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', td),
    orig_lines[seq_len(min(304L, length(orig_lines)))],
    'count if _matchflag == 1',
    'di "MATCHED_ROWS=" r(N)',
    'count if _matchflag == 0',
    'di "UNMATCHED_ROWS=" r(N)'
  ), part1)

  res <- run_dodo(part1, workdir = td, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- res$output
  # Bundled Stata dtalink_example.log (lines 156-159): basic dedup score frequencies 4->3, 5->26, 11->9, 14->3
  expect_true(grepl("4\\s+3", out))
  expect_true(grepl("5\\s+26", out))
  expect_true(grepl("11\\s+9", out))
  expect_true(grepl("14\\s+3", out))
  # Birth certificate EM training weights & linkage: 12 matched rows (trueID 1..6), 3 unmatched (trueID 7, 8)
  expect_true(grepl("MATCHED_ROWS=12", out, fixed = TRUE))
  expect_true(grepl("UNMATCHED_ROWS=3", out, fixed = TRUE))
})

test_that("wave20 leonardomichi-brca-cox-stata matches bundled Stata brca_Cox.log", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "leonardomichi-brca-cox-stata", "files")
  skip_if_not(dir.exists(src), "leonardomichi-brca-cox-stata corpus project not present")

  td <- tempfile("dodo-w20-brca-")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  w20_copy(src, td)

  res <- run_dodo(
    file.path(td, "brca_Cox.do"),
    workdir = td,
    quiet = FALSE,
    extra_args = c("--allow-gui-noop")
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- res$output
  # Verify key Stata brca_Cox.log numbers across every survival command
  expect_true(grepl("stdescribe: subjects = 2982, failures = 1272, time at risk = 21270\\.7384", out))
  expect_true(grepl("stsum: time at risk = 21270\\.7384, incidence rate = 0\\.059800, subjects = 2982, p25 = 4\\.8734, p50 = 11\\.0418", out))
  expect_true(grepl("chi2\\(2\\) = 280\\.87, Pr>chi2 = 0\\.0000", out))
  # Mantel-Haenszel rate ratios (hormon 2 vs 1: crude, adj nodescat, adj nodescat+agecat)
  expect_true(grepl("Rate ratio = 1\\.470\\s+chi2 = 20\\.87\\s+P>chi2 = 0\\.0000\\s+\\[95% CI: 1\\.245, 1\\.735\\]", out))
  expect_true(grepl("Rate ratio = 0\\.847\\s+chi2 = 3\\.54\\s+P>chi2 = 0\\.0601\\s+\\[95% CI: 0\\.713, 1\\.007\\]", out))
  expect_true(grepl("Rate ratio = 0\\.760\\s+chi2 = 9\\.22\\s+P>chi2 = 0\\.0024\\s+\\[95% CI: 0\\.636, 0\\.908\\]", out))
  # xi: stcox interaction + lincom, hr
  expect_true(grepl("_Ihormon_2\\s*\\+\\s*(?:\\[_t\\])?_IhorXnod_2_1", out) && grepl("\\.568605\\d*\\s+\\.?096052", out))
  expect_true(grepl("_Ihormon_2\\s*\\+\\s*(?:\\[_t\\])?_IhorXnod_2_2", out) && grepl("\\.67280[12]\\d*\\s+\\.?094437", out))
  # estat phtest, detail global Schoenfeld test (Stata: chi2 = 125.18, df = 15, p = 0.0000)
  expect_true(grepl("Global test \\|\\s+125\\.18\\s+15\\s+0\\.0000", out))
  # stsplit periodo, at(5) + post-5yr Cox model (Stata: 2,084 episodes, 519 failures, LL = -3520.4441)
  expect_true(grepl("\\(2084 observations \\(episodes\\) created\\)", out))
  expect_true(grepl("Cox regression \\(N = 2084, Failures = 519, Log likelihood = -3520\\.4441", out))
})

test_that("wave20 jespernwulff-powerape-stata matches exact analytical & Stata tierA power", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "jespernwulff-powerape-stata", "files")
  skip_if_not(dir.exists(src), "jespernwulff-powerape-stata corpus project not present")

  td <- tempfile("dodo-w20-powerape-")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  w20_copy(src, td)

  probe <- file.path(td, "check_tierA.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(td, "ado")),
    'foreach f in powerape_core powerape_structs powerape_engine powerape_panel powerape_iv powerape_stata_engine powerape_search powerape_cmd powerape_did powerape_did_cmd {',
    '    do "ado/`f\'.mata"',
    '}',
    'powerape dgp d10, focal(t, binary p(0.5)) baseline(0.30) nodisplay',
    'powerape setape d10, target(0.10) nodisplay',
    'powerape dgp d00, focal(t, binary p(0.5)) baseline(0.30) nodisplay',
    'powerape setape d00, target(0) nodisplay',
    'powerape power d10, n(712) claim(detect) nsim(1000) seed(1) engine(mata) nodisplay nodraws',
    'di "P_V1_MATA=" r(power)',
    'powerape power d10, n(712) claim(minimum) sesoi(0.04) nsim(1000) seed(2) engine(mata) nodisplay nodraws',
    'di "P_MIN_MATA=" r(power)',
    'powerape power d00, n(712) claim(equivalence) sesoi(0.07) nsim(1000) seed(4) engine(mata) nodisplay nodraws',
    'di "P_EQ_MATA=" r(power)',
    'powerape power d10, n(712) claim(detect) nsim(200) seed(5) engine(stata) nodisplay nodraws',
    'di "P_V1_STATA=" r(power)',
    'powerape dgp drare, focal(t, binary p(0.5)) baseline(0.05) nodisplay',
    'powerape setape drare, target(-0.04) nodisplay',
    'powerape power drare, n(300) claim(detect) nsim(400) seed(8) engine(mata) nodisplay nodraws separation(fail)',
    'di "P_RARE_FAIL=" r(power)',
    'powerape power drare, n(300) claim(detect) nsim(400) seed(9) engine(mata) nodisplay nodraws separation(keep)',
    'di "P_RARE_KEEP=" r(power)',
    'powerape power drare, n(300) claim(detect) nsim(150) seed(10) engine(stata) nodisplay nodraws separation(keep)',
    'di "P_RARE_STATA_KEEP=" r(power) " NFAIL=" r(n_failed)',
    'powerape dgp dl, model(logit) focal(t, binary p(0.5)) baseline(0.30) nodisplay',
    'powerape setape dl, target(0.10) nodisplay',
    'powerape power dl, n(500) claim(detect) nsim(300) seed(11) engine(mata) nodisplay nodraws',
    'local pl = r(power)',
    'powerape power d10, n(500) claim(detect) nsim(300) seed(11) engine(mata) nodisplay nodraws',
    'di "SAT_DIFF=" abs(`pl\' - r(power))'
  ), probe)

  res <- run_dodo(probe, workdir = td, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- res$output
  # Exact triple-binomial ground truth from validation/tierA-results.txt:
  # detect = 0.8018, minimum(0.04) = 0.5175, equivalence(0.07) = 0.3060,
  # rare separation(fail) = 0.3503, rare separation(keep) = 0.5602, saturated probit == logit (diff == 0)
  expect_lt(abs(w20_num(out, "P_V1_MATA") - 0.8018), 0.05)
  expect_lt(abs(w20_num(out, "P_MIN_MATA") - 0.5175), 0.06)
  expect_lt(abs(w20_num(out, "P_EQ_MATA") - 0.3060), 0.06)
  expect_lt(abs(w20_num(out, "P_V1_STATA") - 0.8018), 0.10)
  expect_lt(abs(w20_num(out, "P_RARE_FAIL") - 0.3503), 0.09)
  expect_lt(abs(w20_num(out, "P_RARE_KEEP") - 0.5602), 0.09)
  expect_gt(w20_num(out, "P_RARE_KEEP"), w20_num(out, "P_RARE_FAIL") + 0.10)
  expect_lt(abs(w20_num(out, "P_RARE_STATA_KEEP") - 0.5602), 0.12)
  expect_equal(w20_num(out, "NFAIL"), 0)
  expect_equal(w20_num(out, "SAT_DIFF"), 0)
})

test_that("wave20 matthieugomez-regife ife factor extraction matches R svd() oracle", {
  root <- repo_root()
  src <- file.path(root, "corpus", "projects", "matthieugomez-regife", "files")
  skip_if_not(dir.exists(src), "matthieugomez-regife corpus project not present")

  td <- tempfile("dodo-w20-regife-")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  w20_copy(src, td)

  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")

  probe <- file.path(td, "check_ife.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', td),
    'use "data/income-deregulation.dta", clear',
    'bysort statecode: egen m_y = mean(p50)',
    'gen double y_dm = p50 - m_y',
    'ife y_dm, factors(fei = statecode fey = year, 1) residuals(res1)',
    'gen double err1 = abs(y_dm - (fei1 * fey1 + res1))',
    'sum err1, meanonly',
    'di "IFE1_MAXERR=" r(max)',
    'sum res1, detail',
    'di "IFE1_SSR=" r(Var) * (r(N) - 1)',
    'drop fei1 fey1 res1 err1',
    'ife y_dm, factors(fei = statecode fey = year, 2) residuals(res2)',
    'gen double err2 = abs(y_dm - (fei1 * fey1 + fei2 * fey2 + res2))',
    'sum err2, meanonly',
    'di "IFE2_MAXERR=" r(max)',
    'sum res2, detail',
    'di "IFE2_SSR=" r(Var) * (r(N) - 1)'
  ), probe)

  res <- run_dodo(probe, workdir = td, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out <- res$output

  # Independent R SVD ground truth on data/income-deregulation.dta
  df <- as.data.frame(haven::read_dta(file.path(src, "data/income-deregulation.dta")))
  df$y_dm <- df$p50 - ave(df$p50, df$statecode)
  mat_wide <- reshape(df[, c("statecode", "year", "y_dm")], idvar = "statecode", timevar = "year", direction = "wide")
  sv <- svd(as.matrix(mat_wide[, -1]))$d
  r_ssr1 <- sum(sv[-1]^2)
  r_ssr2 <- sum(sv[-(1:2)]^2)

  expect_lt(w20_num(out, "IFE1_MAXERR"), 1e-12)
  expect_lt(w20_num(out, "IFE2_MAXERR"), 1e-12)
  expect_equal(w20_num(out, "IFE1_SSR"), r_ssr1, tolerance = 1e-7)
  expect_equal(w20_num(out, "IFE2_SSR"), r_ssr2, tolerance = 1e-7)
})
