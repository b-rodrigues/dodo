# Wave 26: ipdmetan-ucl (two-stage IPD Cox meta-analysis vs Stata 2020 log)
# and WTO/UNCTAD structural gravity PPML verification (pachadotdev-tradepolicy,
# skipped automatically when the large local Chapter2Application1.dta is absent).

test_that("ipdmetan-ucl matches Stata 2020 metan_test_11Nov2020_log.smcl", {
  ipd_src <- file.path(repo_root(), "corpus/projects/ipdmetan-ucl/files/src")
  metan_src <- file.path(repo_root(), "corpus/projects/metan-ucl/files/src")
  skip_if_not(dir.exists(ipd_src) && dir.exists(metan_src))
  tmp <- tempfile("dodo-ipdmetan-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_ipdmetan.do")
  writeLines(c(
    sprintf('adopath + "%s"', ipd_src),
    sprintf('adopath + "%s"', metan_src),
    sprintf('use "%s", clear', file.path(ipd_src, "ipdmetan_example.dta")),
    "stset tcens, failure(fail)",
    "ipdmetan, study(trialid) nograph hr : stcox trt",
    'display "IPD_K=" %12.0f r(k) " IPD_N=" %12.0f r(n)',
    'display "IPD_HR=" %12.8f r(ES) " IPD_LCI=" %12.8f r(ci_low) " IPD_UCI=" %12.8f r(ci_upp)',
    'display "IPD_Q=" %12.6f r(Q) " IPD_DF=" %12.0f r(df) " IPD_ISQ=" %12.4f r(Isq)',
    "matrix C = r(coeffs)",
    'display "IPD_TR1=" %12.6f exp(C[1,2]) " IPD_TR2=" %12.6f exp(C[2,2]) " IPD_TR10=" %12.6f exp(C[10,2])'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  expect_equal(getn("IPD_K"), 10)
  expect_equal(getn("IPD_N"), 1642)
  expect_equal(round(getn("IPD_HR"), 3), 1.135)
  expect_equal(round(getn("IPD_LCI"), 3), 1.005)
  expect_equal(round(getn("IPD_UCI"), 3), 1.281)
  expect_equal(round(getn("IPD_Q"), 2), 31.73)
  expect_equal(getn("IPD_DF"), 9)
  expect_equal(round(getn("IPD_ISQ"), 1), 71.6)
  expect_equal(round(getn("IPD_TR1"), 3), 1.466)
  expect_equal(round(getn("IPD_TR2"), 3), 1.170)
  expect_equal(round(getn("IPD_TR10"), 3), 0.706)
})

test_that("tradepolicy TradeWithoutBorder (2006) matches WTO/UNCTAD Stata PPML log", {
  dta <- file.path(
    repo_root(),
    "corpus/projects/pachadotdev-tradepolicy/files/00-application-files/Chapter2/Datasets/Chapter2Application1.dta"
  )
  skip_if_not(file.exists(dta))
  tmp <- tempfile("dodo-tp-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_tp.do")
  writeLines(c(
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/ppmlhdfe-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/reghdfe-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/ftools-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/stata-require-sergiocorreia/files/src")),
    sprintf('use "%s", clear', dta),
    "keep if year == 2006",
    "gen ln_DIST = ln(DIST)",
    "gen INTL_BRDR = (exporter != importer)",
    "ppmlhdfe trade ln_DIST CNTG INTL_BRDR, absorb(exporter importer) vce(robust)",
    'display "TP_DIST=" %12.7f _b[ln_DIST] " TP_DIST_SE=" %12.7f _se[ln_DIST]',
    'display "TP_CNTG=" %12.7f _b[CNTG] " TP_CNTG_SE=" %12.7f _se[CNTG]',
    'display "TP_BRDR=" %12.7f _b[INTL_BRDR] " TP_BRDR_SE=" %12.7f _se[INTL_BRDR]'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  expect_equal(round(getn("TP_DIST"), 7), -0.7912879)
  expect_equal(round(getn("TP_DIST_SE"), 7), 0.0501494)
  expect_equal(round(getn("TP_CNTG"), 7), 0.6736456)
  expect_equal(round(getn("TP_CNTG_SE"), 7), 0.1073719)
  expect_equal(round(getn("TP_BRDR"), 5), -2.47445)
  expect_equal(round(getn("TP_BRDR_SE"), 7), 0.1193816)
})
