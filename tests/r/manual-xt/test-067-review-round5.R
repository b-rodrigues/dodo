# Round-5 PR review regression tests for [XT].

r5_run_kv <- function(stata_code, df = NULL, data = character(), env = parent.frame()) {
  preamble <- ""
  tmp_csv <- NULL
  if (!is.null(df)) {
    tmp_csv <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp_csv), add = TRUE)
    write.csv(df, tmp_csv, row.names = FALSE, na = "")
    preamble <- sprintf(
      'import delimited using "%s", clear\n',
      normalizePath(tmp_csv, winslash = "/", mustWork = TRUE)
    )
  }
  res <- run_manual_example(paste0(preamble, stata_code), data = data, env = env)
  expect_identical(res$status, 0L, info = paste("Dodo exited non-zero:\n", res$output))
  kv_lines <- grep("^KV:[^=]+=", res$lines, value = TRUE)
  kv <- list()
  for (ln in kv_lines) {
    body <- sub("^KV:", "", ln)
    eq <- regexpr("=", body, fixed = TRUE)
    k <- substr(body, 1L, eq - 1L)
    v <- trimws(substr(body, eq + 1L, nchar(body)))
    kv[[k]] <- v
  }
  list(kv = kv, output = res$output, lines = res$lines, workdir = res$workdir)
}

r5_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r5_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
  res
}

# ===========================================================================
# 1. vce(bootstrap) / vce(jackknife) for RE and PA binary models
# ===========================================================================
test_that("round5: vce(bootstrap)/vce(jackknife) delegate for RE and PA binary models", {
  set.seed(501)
  N <- 45L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.7)
    x <- rnorm(T_len)
    y <- as.integer(0.2 + 0.8 * x + u + rnorm(T_len) > 0)
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, x = x)
  }
  df <- do.call(rbind, rows)

  res <- r5_run_kv(
    '
xtset id t
xtprobit y x
display "KV:pr_oim_se=" %21.15g _se[x]
xtprobit y x, vce(bootstrap, reps(5) seed(42))
display "KV:pr_bs_vce=" e(vce)
display "KV:pr_bs_vt=" e(vcetype)
display "KV:pr_bs_se=" %21.15g _se[y:x]

xtlogit y x, re
display "KV:lg_oim_se=" %21.15g _se[x]
xtlogit y x, re vce(jackknife)
display "KV:lg_jk_vce=" e(vce)
display "KV:lg_jk_vt=" e(vcetype)
display "KV:lg_jk_se=" %21.15g _se[y:x]

xtcloglog y x, pa
display "KV:cl_pa_se=" %21.15g _se[x]
xtcloglog y x, pa vce(bootstrap, reps(5) seed(42))
display "KV:cl_bs_vce=" e(vce)
display "KV:cl_bs_vt=" e(vcetype)
display "KV:cl_bs_se=" %21.15g _se[x]
',
    df = df
  )
  expect_identical(res$kv$pr_bs_vce, "bootstrap")
  expect_match(res$kv$pr_bs_vt, "Bootstrap", ignore.case = TRUE)
  expect_true(is.finite(as.numeric(res$kv$pr_bs_se)))
  expect_false(abs(as.numeric(res$kv$pr_bs_se) - as.numeric(res$kv$pr_oim_se)) < 1e-12)

  expect_identical(res$kv$lg_jk_vce, "jackknife")
  expect_match(res$kv$lg_jk_vt, "Jackknife", ignore.case = TRUE)
  expect_true(is.finite(as.numeric(res$kv$lg_jk_se)))
  expect_false(abs(as.numeric(res$kv$lg_jk_se) - as.numeric(res$kv$lg_oim_se)) < 1e-12)

  expect_identical(res$kv$cl_bs_vce, "bootstrap")
  expect_match(res$kv$cl_bs_vt, "Bootstrap", ignore.case = TRUE)
  expect_true(is.finite(as.numeric(res$kv$cl_bs_se)))
  expect_false(abs(as.numeric(res$kv$cl_bs_se) - as.numeric(res$kv$cl_pa_se)) < 1e-12)
})

# ===========================================================================
# 2. xtheckman predict validation, posterior quadrature scores, and margins
#    tables for xtheckman & xtstreg
# ===========================================================================
test_that("round5: xtheckman predict guards, quadrature scores, and full margins tables", {
  r5_expect_rc(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
predict bad, stdp
',
    data = "wagework",
    expected_rc = 198L
  )
  r5_expect_rc(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
predict s1, scores
',
    data = "wagework",
    expected_rc = 102L
  )
  r5_expect_rc(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
predict s1 s2 s3, scores
',
    data = "wagework",
    expected_rc = 103L
  )

  hk <- r5_run_kv(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
predict sc*, scores
quietly summarize sc1
display "KV:sc1_sum=" %21.15g r(sum)
display "KV:sc1_n=" r(N)
quietly summarize sc2
display "KV:sc2_sum=" %21.15g r(sum)
display "KV:sc2_n=" r(N)

display "===HK_MARG==="
margins
display "===HK_DYDX==="
margins, dydx(tenure market)
matrix T = r(table)
display "KV:hk_b1=" %21.15g T[1,1]
display "KV:hk_se1=" %21.15g T[2,1]
display "===HK_END==="
',
    data = "wagework"
  )
  expect_equal(as.integer(hk$kv$sc1_n), 2400L)
  expect_equal(as.integer(hk$kv$sc2_n), 2400L)
  # Posterior quadrature-weighted scores wrt intercept terms must sum to ~0 at the MLE.
  expect_lt(abs(as.numeric(hk$kv$sc1_sum)), 1e-1)
  expect_lt(abs(as.numeric(hk$kv$sc2_sum)), 1e-1)

  hk_m <- manual_section(hk, "===HK_MARG===", "===HK_DYDX===")
  expect_manual_output_match(hk_m, "Delta-method")
  expect_manual_output_match(hk_m, "std\\. err\\.")
  expect_manual_output_match(hk_m, "P>\\|z\\|")
  expect_manual_output_match(hk_m, "\\[95% conf\\. interval\\]")

  hk_d <- manual_section(hk, "===HK_DYDX===", "===HK_END===")
  expect_manual_output_match(hk_d, "Delta-method")
  expect_manual_output_match(hk_d, "dy/dx wrt:\\s+tenure market")
  expect_manual_output_match(hk_d, "\\[95% conf\\. interval\\]")
  expect_true(is.finite(as.numeric(hk$kv$hk_b1)))
  expect_true(is.finite(as.numeric(hk$kv$hk_se1)) && as.numeric(hk$kv$hk_se1) > 0)

  st <- r5_run_kv(
    '
use "catheter.dta", clear
quietly xtset patient
quietly xtstreg age female, distribution(weibull)
display "===ST_MARG==="
margins
display "===ST_DYDX==="
margins, dydx(age)
matrix T = r(table)
display "KV:st_b1=" %21.15g T[1,1]
display "KV:st_se1=" %21.15g T[2,1]
display "===ST_END==="
',
    data = "catheter"
  )
  st_m <- manual_section(st, "===ST_MARG===", "===ST_DYDX===")
  expect_manual_output_match(st_m, "Delta-method")
  expect_manual_output_match(st_m, "std\\. err\\.")
  expect_manual_output_match(st_m, "P>\\|z\\|")
  expect_manual_output_match(st_m, "\\[95% conf\\. interval\\]")

  st_d <- manual_section(st, "===ST_DYDX===", "===ST_END===")
  expect_manual_output_match(st_d, "Delta-method")
  expect_manual_output_match(st_d, "dy/dx wrt:\\s+age")
  expect_manual_output_match(st_d, "\\[95% conf\\. interval\\]")
  expect_true(is.finite(as.numeric(st$kv$st_b1)))
  expect_true(is.finite(as.numeric(st$kv$st_se1)) && as.numeric(st$kv$st_se1) > 0)
})

# ===========================================================================
# 3. xtunitroot ips rejects lag orders > 8
# ===========================================================================
test_that("round5: xtunitroot ips rejects lags > 8 with r(198)", {
  r5_expect_rc(
    '
use "pennxrate.dta", clear
xtunitroot ips lnrxrate if g7, lags(10)
',
    data = "pennxrate",
    expected_rc = 198L
  )
  r5_expect_rc(
    '
use "pennxrate.dta", clear
xtunitroot ips lnrxrate if g7, lags(aic 10)
',
    data = "pennxrate",
    expected_rc = 198L
  )
})

# ===========================================================================
# 4. Custom [XT] margins rejects unparsed at() clauses
# ===========================================================================
test_that("round5: custom XT margins rejects malformed at() clauses with r(198)", {
  r5_expect_rc(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
margins, at((mean) age)
',
    data = "wagework",
    expected_rc = 198L
  )
  r5_expect_rc(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)
margins, at(age)
',
    data = "wagework",
    expected_rc = 198L
  )
})

# ===========================================================================
# 5. Empty-varlist replay for all 11 previously missing [XT] commands
# ===========================================================================
test_that("round5: empty-varlist replay works with level(90) and rejects estimation opts", {
  check_replay <- function(label, fit_cmd, replay_cmd, bad_opt_cmd, data) {
    res <- r5_run_kv(
      sprintf(
        '
%s
%s
display "KV:lvl_def=" r(level)
%s, level(90)
display "KV:lvl_90=" r(level)
matrix T90 = r(table)
display "KV:b1=" %%21.15g T90[1,1]
display "KV:ll1=" %%21.15g T90[5,1]
display "KV:ul1=" %%21.15g T90[6,1]
capture noisily %s
display "KV:bad_rc=" _rc
',
        fit_cmd, replay_cmd, replay_cmd, bad_opt_cmd
      ),
      data = data
    )
    expect_equal(as.numeric(res$kv$lvl_def), 95, info = paste(label, res$output))
    expect_equal(as.numeric(res$kv$lvl_90), 90, info = paste(label, res$output))
    expect_true(is.finite(as.numeric(res$kv$ll1)) && is.finite(as.numeric(res$kv$ul1)), info = label)
    expect_lt(as.numeric(res$kv$ll1), as.numeric(res$kv$ul1))
    expect_equal(as.integer(res$kv$bad_rc), 198L, info = paste(label, res$output))
  }

  check_replay(
    "xtheckman",
    'use "wagework.dta", clear\nxtset personid year\nquietly xtheckman wage age tenure, select(working = age market)',
    "xtheckman",
    "xtheckman, norecorrelation",
    "wagework"
  )
  check_replay(
    "xtregar",
    'use "grunfeld.dta", clear\nxtset company year\nquietly xtregar invest mvalue kstock, fe',
    "xtregar",
    "xtregar, re",
    "grunfeld"
  )
  check_replay(
    "xtgls",
    'use "invest2.dta", clear\nxtset company time\nquietly xtgls invest market stock',
    "xtgls",
    "xtgls, igls",
    "invest2"
  )
  check_replay(
    "xtpcse",
    'use "grunfeld.dta", clear\nxtset company year\nquietly xtpcse invest mvalue kstock',
    "xtpcse",
    "xtpcse, hetonly",
    "grunfeld"
  )
  check_replay(
    "xtrc",
    'use "invest2.dta", clear\nxtset company time\nquietly xtrc invest market stock',
    "xtrc",
    "xtrc, noconstant",
    "invest2"
  )
  check_replay(
    "xtivreg",
    'use "abdata.dta", clear\nxtset id year\nquietly xtivreg n w (k = ys), fe',
    "xtivreg",
    "xtivreg, re",
    "abdata"
  )
  check_replay(
    "xthtaylor",
    'use "psidextract.dta", clear\nxtset id t\nquietly xthtaylor lwage exp exp2 wks ms union ed fem blk, endog(exp exp2 wks ed)',
    "xthtaylor",
    "xthtaylor, amacurdy",
    "psidextract"
  )
  check_replay(
    "xtabond",
    'use "abdata.dta", clear\nxtset id year\nquietly xtabond n w k, lags(1)',
    "xtabond",
    "xtabond, twostep",
    "abdata"
  )
  check_replay(
    "xtdpd",
    'use "abdata.dta", clear\nxtset id year\nquietly xtdpd n L.n w k, dgmmiv(n, lagrange(2 3)) div(w k)',
    "xtdpd",
    "xtdpd, twostep",
    "abdata"
  )
  check_replay(
    "xtdpdsys",
    'use "abdata.dta", clear\nxtset id year\nquietly xtdpdsys n w k, lags(1)',
    "xtdpdsys",
    "xtdpdsys, twostep",
    "abdata"
  )
  check_replay(
    "xtvar",
    'use "swedishgov.dta", clear\nquietly xtvar expenditures revenues grants',
    "xtvar",
    "xtvar, onestep",
    "swedishgov"
  )
})

# ===========================================================================
# 6. .ster round-trip preserves XtEstState across estimates save/use
# ===========================================================================
test_that("round5: .ster estimates save/use preserves XtEstState for XT postestimation", {
  # xtprobit: quadchk, predict, margins
  res_pr <- r5_run_kv(
    '
use "quad2.dta", clear
xtset id
quietly xtprobit z x1 x2
estimates save "m_pr.ster", replace
estimates clear
estimates use "m_pr.ster"
quadchk 8 16, nooutput
predict p_pr, pr
quietly summarize p_pr
display "KV:pr_n=" r(N)
margins
matrix T = r(table)
display "KV:pr_m=" %21.15g T[1,1]
',
    data = "quad2"
  )
  expect_gt(as.integer(res_pr$kv$pr_n), 0L)
  expect_true(is.finite(as.numeric(res_pr$kv$pr_m)))

  # xtheckman: predict, margins, replay
  res_hk <- r5_run_kv(
    '
use "wagework.dta", clear
xtset personid year
quietly xtheckman wage age tenure, select(working = age market)
estimates save "m_hk.ster", replace
estimates clear
estimates use "m_hk.ster"
xtheckman
predict p_yc, ycond
quietly summarize p_yc
display "KV:hk_n=" r(N)
margins
matrix T = r(table)
display "KV:hk_m=" %21.15g T[1,1]
',
    data = "wagework"
  )
  expect_equal(as.integer(res_hk$kv$hk_n), 2400L)
  expect_true(is.finite(as.numeric(res_hk$kv$hk_m)))

  # xtgee: estat wcorrelation, predict
  res_gee <- r5_run_kv(
    '
use "nlswork2.dta", clear
xtset idcode year
quietly xtgee ln_wage grade age if idcode <= 200, family(gaussian) link(identity) corr(exchangeable)
estimates save "m_gee.ster", replace
estimates clear
estimates use "m_gee.ster"
estat wcorrelation
predict p_mu, mu
quietly summarize p_mu
display "KV:gee_n=" r(N)
',
    data = "nlswork2"
  )
  expect_gt(as.integer(res_gee$kv$gee_n), 0L)

  # xtabond: estat sargan (one-step non-robust), estat abond (vce(robust)), replay
  res_ab <- r5_run_kv(
    '
use "abdata.dta", clear
xtset id year
quietly xtabond n w k, lags(1)
estimates save "m_ab.ster", replace
estimates clear
estimates use "m_ab.ster"
xtabond
estat sargan
display "KV:sargan=" %21.15g r(chi2)

quietly xtabond n w k, lags(1) vce(robust)
estimates save "m_abr.ster", replace
estimates clear
estimates use "m_abr.ster"
estat abond
display "KV:arm1=" %21.15g r(arm1)
',
    data = "abdata"
  )
  expect_true(is.finite(as.numeric(res_ab$kv$sargan)))
  expect_true(is.finite(as.numeric(res_ab$kv$arm1)))

  # xtvar: vargranger, varstable, replay
  res_var <- r5_run_kv(
    '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants
estimates save "m_var.ster", replace
estimates clear
estimates use "m_var.ster"
xtvar
vargranger
varstable
display "KV:var_ok=1"
',
    data = "swedishgov"
  )
  expect_identical(res_var$kv$var_ok, "1")
})

# ===========================================================================
# 7. Smaller edge cases: xtdata, quadchk, irf cgraph, xtgls/xtpcse validation
# ===========================================================================
test_that("round5: xtdata collision, quadchk sample/header, irf cgraph routing, xtgls/xtpcse validation", {
  # xtdata, clear re ratio(0.5) with empty varlist and existing constant -> r(110)
  r5_expect_rc(
    '
use "xtdatasmpl.dta", clear
xtset idcode year
gen constant = 99
xtdata, clear re ratio(0.5)
',
    data = "xtdatasmpl",
    expected_rc = 110L
  )

  # quadchk after xtintreg formats cleanly ("model:") and errors r(459) after row drop
  qc <- r5_run_kv(
    '
use "nlswork5.dta", clear
quietly xtintreg ln_wage1 ln_wage2 age grade if idcode <= 300, intreg
display "===QC_INT==="
quadchk 8 16, nooutput
display "===QC_END==="
drop in 1/10
capture noisily quadchk 8 16, nooutput
display "KV:drop_rc=" _rc
',
    data = "nlswork5"
  )
  qc_sec <- manual_section(qc, "===QC_INT===", "===QC_END===")
  expect_manual_output_match(qc_sec, "^\\s*model:\\s+")
  expect_equal(as.integer(qc$kv$drop_rc), 459L)

  # irf cgraph nested parentheses, unbalanced parens r(198), invalid spec r(198), missing result r(111)
  cg <- r5_run_kv(
    '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants
irf set "r5_irf", replace
irf create xt_m, step(4)
irf cgraph (xt_m expenditures revenues oirf, ytitle("Shock (bps)"))
display "KV:cg_xt_ok=1"
capture noisily irf cgraph (xt_m expenditures revenues oirf
display "KV:cg_unbal_rc=" _rc
capture noisily irf cgraph (xt_m expenditures)
display "KV:cg_short_rc=" _rc
capture noisily irf cgraph (missing_m expenditures revenues oirf)
display "KV:cg_miss_rc=" _rc
',
    data = "swedishgov"
  )
  expect_identical(cg$kv$cg_xt_ok, "1")
  expect_equal(as.integer(cg$kv$cg_unbal_rc), 198L)
  expect_equal(as.integer(cg$kv$cg_short_rc), 198L)
  expect_equal(as.integer(cg$kv$cg_miss_rc), 111L)

  # Invalid options in xtgls / xtpcse -> r(198)
  r5_expect_rc('use "invest2.dta", clear\nxtset company time\nxtgls invest market stock, panels(bogus)', data = "invest2", expected_rc = 198L)
  r5_expect_rc('use "invest2.dta", clear\nxtset company time\nxtgls invest market stock, corr(bogus)', data = "invest2", expected_rc = 198L)
  r5_expect_rc('use "invest2.dta", clear\nxtset company time\nxtgls invest market stock, corr(ar1) rhotype(bogus)', data = "invest2", expected_rc = 198L)
  r5_expect_rc('use "grunfeld.dta", clear\nxtset company year\nxtpcse invest mvalue kstock, corr(unstructured)', data = "grunfeld", expected_rc = 198L)
  r5_expect_rc('use "grunfeld.dta", clear\nxtset company year\nxtpcse invest mvalue kstock, corr(bogus)', data = "grunfeld", expected_rc = 198L)
  r5_expect_rc('use "grunfeld.dta", clear\nxtset company year\nxtpcse invest mvalue kstock, corr(ar1) rhotype(bogus)', data = "grunfeld", expected_rc = 198L)
})
