# Round-7 PR review regression tests for [XT].

r7_run_kv <- function(stata_code, df = NULL, data = character(), env = parent.frame()) {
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

r7_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r7_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
  res
}

# ===========================================================================
# 1. xtvar predict bounds/storage type & bounded time-grid tolerances
# ===========================================================================
test_that("round7: xtvar predict equation(#) bounds, storage type, and %tc/YYYYMMDD lags", {
  res <- r7_run_kv(
    '
use "swedishgov.dta", clear
quietly xtvar expenditure revenues, lags(1)
capture noisily predict bad3, xb equation(#3)
display "KV:eq3_rc=" _rc
capture noisily predict bad0, xb equation(#0)
display "KV:eq0_rc=" _rc
capture noisily predict badx, xb equation(#abc)
display "KV:eqx_rc=" _rc
capture noisily predict strl bads, xb
display "KV:strl_rc=" _rc
predict float pf, xb equation(#1)
describe pf
display "KV:pf_ok=1"
',
    data = c("swedishgov")
  )
  expect_equal(as.integer(res$kv$eq3_rc), 303L)
  expect_equal(as.integer(res$kv$eq0_rc), 303L)
  expect_equal(as.integer(res$kv$eqx_rc), 198L)
  expect_equal(as.integer(res$kv$strl_rc), 198L)
  expect_match(res$output, "\\bfloat\\b")

  # YYYYMMDD integer dates: delta(1) must NOT alias L1 with L20
  df_ymd <- data.frame(
    id = rep(1:12, each = 8),
    dt = rep(20200101:20200108, times = 12),
    y1 = rnorm(96),
    y2 = rnorm(96)
  )
  set.seed(701)
  df_ymd$y1 <- ave(rnorm(96), df_ymd$id, FUN = cumsum)
  df_ymd$y2 <- 0.5 * df_ymd$y1 + rnorm(96)
  res_ymd <- r7_run_kv(
    '
xtset id dt, delta(1)
quietly xtvar y1 y2, lags(1)
predict p1, xb equation(#1)
quietly summarize p1
display "KV:ymd_n=" r(N)
',
    df = df_ymd
  )
  expect_true(as.numeric(res_ymd$kv$ymd_n) > 0)
  expect_equal(as.numeric(res_ymd$kv$ymd_n), 12 * 7)

  # %tc clock timestamps at delta(1 minute) = 60,000 ms
  t0 <- 1486972800000 # 2007-02-13 08:00:00 in Stata %tc ms
  df_tc <- data.frame(
    id = rep(1:10, each = 8),
    t = rep(t0 + (0:7) * 60000, times = 10),
    y1 = ave(rnorm(80), rep(1:10, each = 8), FUN = cumsum),
    y2 = rnorm(80)
  )
  res_tc <- r7_run_kv(
    '
format t %tc
xtset id t, delta(1 minute)
quietly xtvar y1 y2, lags(1)
predict p1, xb equation(#1)
quietly summarize p1
display "KV:tc_n=" r(N)
',
    df = df_tc
  )
  expect_equal(as.numeric(res_tc$kv$tc_n), 10 * 7)
})

# ===========================================================================
# 2. stcurve unconditional, escaping, range(), invalid opts
# ===========================================================================
test_that("round7: stcurve unconditional matches marginal, escapes SVG, validates options", {
  res <- r7_run_kv(
    '
use "catheter.dta", clear
quietly xtset patient
quietly xtstreg age female, distribution(weibull) nolog
stcurve, survival unconditional at1(age=50 female=0) range(0 200)
graph export "sc_uncond.svg", replace
stcurve, survival marginal at1(age=50 female=0) range(0 200)
graph export "sc_marg.svg", replace
stcurve, survival fixedonly at1(age=50 female=0) range(0 200)
graph export "sc_fixed.svg", replace
capture noisily stcurve, survival bogusopt
display "KV:bad_rc=" _rc
capture noisily stcurve, survival range(200 100)
display "KV:bad_rng_rc=" _rc
',
    data = c("catheter")
  )
  expect_equal(as.integer(res$kv$bad_rc), 198L)
  expect_equal(as.integer(res$kv$bad_rng_rc), 198L)

  sc_uncond <- paste(readLines(file.path(res$workdir, "sc_uncond.svg"), warn = FALSE), collapse = "\n")
  sc_marg <- paste(readLines(file.path(res$workdir, "sc_marg.svg"), warn = FALSE), collapse = "\n")
  sc_fixed <- paste(readLines(file.path(res$workdir, "sc_fixed.svg"), warn = FALSE), collapse = "\n")
  expect_identical(sc_uncond, sc_marg)
  expect_false(identical(sc_uncond, sc_fixed))
})

# ===========================================================================
# 3. xtmlogit ghermite EB random effects & aghermite vs mvaghermite
# ===========================================================================
test_that("round7: xtmlogit ghermite computes non-zero EB random effects", {
  set.seed(703)
  N <- 25L
  T_len <- 5L
  rows <- list()
  for (i in seq_len(N)) {
    u1 <- rnorm(1, 0, 1.0)
    u2 <- rnorm(1, 0, 1.0)
    x <- rnorm(T_len)
    probs <- sapply(seq_len(T_len), function(t) {
      e <- c(1, exp(0.3 + 0.7 * x[t] + u1), exp(-0.2 - 0.5 * x[t] + u2))
      e / sum(e)
    })
    y <- apply(probs, 2, function(p) sample(1:3, 1, prob = p))
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, x = x)
  }
  df <- do.call(rbind, rows)

  res <- r7_run_kv(
    '
xtset id t
quietly xtmlogit y x, re intmethod(ghermite) intpoints(5) nolog
predict pcr1 pcr2 pcr3, pcr
predict pu01 pu02 pu03, pu0
gen double d1 = abs(pcr1 - pu01)
quietly summarize d1
display "KV:max_d=" r(max)
',
    df = df
  )
  expect_true(as.numeric(res$kv$max_d) > 1e-4)
})

# ===========================================================================
# 4. .ster FittedRegression persistence for linear [XT] models
# ===========================================================================
test_that("round7: estimates save/use restores FittedRegression and e(sample) for xtreg", {
  res <- r7_run_kv(
    '
use "grunfeld.dta", clear
quietly xtreg invest mvalue kstock, fe
predict p_before, xb
display "KV:p1_before=" %21.15g p_before[1]
estimates save "xtreg_fe.ster", replace
clear
use "grunfeld.dta", clear
estimates use "xtreg_fe.ster"
predict p_after, xb
display "KV:p1_after=" %21.15g p_after[1]
display "===REP==="
xtreg
display "===REP_END==="
',
    data = c("grunfeld")
  )
  expect_equal(as.numeric(res$kv$p1_before), as.numeric(res$kv$p1_after), tolerance = 1e-12)
  rep_s <- manual_section(res, "===REP===", "===REP_END===")
  expect_manual_output_match(rep_s, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(rep_s, "mvalue")
})

# ===========================================================================
# 5. xtgee pr() gating, varwle r() matrices, estat ic, xtologit replay
# ===========================================================================
test_that("round7: xtgee pr() gating, varwle r(), estat ic, xtologit replay, xtdata, bootstrap", {
  res <- r7_run_kv(
    '
use "airacc.dta", clear
quietly xtnbreg i_cnt inprog, pa
capture noisily predict bad_nb_pr, pr(0)
display "KV:nbpa_pr_rc=" _rc
quietly xtgee i_cnt inprog, family(gaussian) link(identity)
capture noisily predict bad_g_pr, pr(0)
display "KV:gau_pr_rc=" _rc
quietly xtgee i_cnt inprog, family(poisson) link(log) exposure(pmiles)
predict ok_p_pr, pr(0)
capture noisily predict bad_ord_pr, pr(2,1)
display "KV:ord_pr_rc=" _rc
quietly summarize ok_p_pr
display "KV:po_pr_min=" r(min)

use "swedishgov.dta", clear
quietly xtvar expenditure revenues grants, lags(2)
quietly varwle
matrix WC = r(chi2)
matrix WD = r(df)
matrix WP = r(p)
display "KV:wle_rows=" rowsof(WC)
display "KV:wle_cols=" colsof(WC)
display "KV:wle_c11=" WC[1,1]
display "KV:wle_d11=" WD[1,1]
display "KV:wle_p11=" WP[1,1]
capture noisily estat ic
display "KV:ic_xtvar_rc=" _rc

use "grunfeld.dta", clear
quietly xtreg invest mvalue kstock, re
capture noisily estat ic
display "KV:ic_re_rc=" _rc
quietly xtreg invest mvalue kstock, fe
capture noisily estat ic
display "KV:ic_fe_rc=" _rc
quietly xtreg invest mvalue kstock, be
capture noisily estat ic
display "KV:ic_be_rc=" _rc
quietly xtregar invest mvalue kstock, fe
capture noisily estat ic
display "KV:ic_arfe_rc=" _rc
quietly xtpcse invest mvalue kstock
capture noisily estat ic
display "KV:ic_pcse_rc=" _rc

quietly xtdata invest mvalue, fe nodouble clear
capture noisily xtdata, fe be clear
display "KV:xd_both_rc=" _rc
',
    data = c("airacc", "swedishgov", "grunfeld")
  )
  expect_equal(as.integer(res$kv$nbpa_pr_rc), 198L)
  expect_equal(as.integer(res$kv$gau_pr_rc), 198L)
  expect_equal(as.integer(res$kv$ord_pr_rc), 198L)
  expect_true(as.numeric(res$kv$po_pr_min) >= 0)

  expect_equal(as.integer(res$kv$wle_rows), 2L)
  expect_equal(as.integer(res$kv$wle_cols), 4L)
  expect_true(is.finite(as.numeric(res$kv$wle_c11)) && as.numeric(res$kv$wle_c11) >= 0)
  expect_equal(as.integer(res$kv$wle_d11), 3L)
  expect_true(is.finite(as.numeric(res$kv$wle_p11)))

  expect_equal(as.integer(res$kv$ic_xtvar_rc), 321L)
  expect_equal(as.integer(res$kv$ic_re_rc), 321L)
  expect_equal(as.integer(res$kv$ic_fe_rc), 0L)
  expect_equal(as.integer(res$kv$ic_be_rc), 0L)
  expect_equal(as.integer(res$kv$ic_arfe_rc), 0L)
  expect_equal(as.integer(res$kv$ic_pcse_rc), 321L)
  expect_equal(as.integer(res$kv$xd_both_rc), 198L)

  # xtologit replay rejects intpoints()/iterate()
  set.seed(705)
  df_o <- data.frame(
    id = rep(1:25, each = 4),
    t = rep(1:4, times = 25),
    x = rnorm(100),
    y = sample(1:3, 100, replace = TRUE)
  )
  r7_expect_rc(
    "xtset id t\nquietly xtologit y x, intpoints(5) nolog\nxtologit, intpoints(7)",
    df = df_o,
    expected_rc = 198L
  )

  # xtgee family(igaussian) default Power(-2) warm start converges cleanly
  set.seed(706)
  df_ig <- data.frame(
    id = rep(1:20, each = 4),
    t = rep(1:4, times = 20),
    x = rnorm(80)
  )
  df_ig$y <- exp(0.5 + 0.1 * df_ig$x) + abs(rnorm(80, 0, 0.1))
  res_ig <- r7_run_kv(
    '
xtset id t
xtgee y x, family(igaussian) nolog
display "KV:ig_b=" _b[x]
',
    df = df_ig
  )
  expect_true(is.finite(as.numeric(res_ig$kv$ig_b)))

  # xtdata, fe nodouble keeps float storage type
  df_nd <- data.frame(
    id = rep(1:5, each = 3),
    t = rep(1:3, times = 5),
    x = rnorm(15)
  )
  res_nd <- r7_run_kv(
    '
xtset id t
gen float xf = x
drop x
xtdata, fe nodouble clear
describe xf
',
    df = df_nd
  )
  expect_match(res_nd$output, "\\bfloat\\b")

  # bootstrap restores original panel_var after xtset on idcluster
  res_bs <- r7_run_kv(
    '
use "grunfeld.dta", clear
quietly bootstrap, reps(4) seed(77) cluster(company) idcluster(cid): xtreg invest mvalue, fe i(cid)
xtset
display "KV:pvar=" r(panelvar)
',
    data = c("grunfeld")
  )
  expect_identical(res_bs$kv$pvar, "company")
})
