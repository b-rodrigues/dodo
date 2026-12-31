# Round-4 PR review regression tests for [XT].

r4_run_kv <- function(stata_code, df = NULL, data = character(), env = parent.frame()) {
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

r4_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r4_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
  res
}

# ===========================================================================
# 1. D. prefixes in dynamic panel GMM (xtabond, xtdpd, xtdpdsys) and xtvar
# ===========================================================================
test_that("round4: D. prefixes are honored in xtabond/xtdpd/xtdpdsys and rejected where invalid", {
  set.seed(401)
  N <- 40L
  T_len <- 7L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.5)
    w <- cumsum(rnorm(T_len))
    n <- numeric(T_len)
    n[1] <- u + rnorm(1)
    for (t in 2:T_len) {
      n[t] <- 0.45 * n[t - 1] + 0.6 * (w[t] - w[t - 1]) + u + rnorm(1, 0, 0.5)
    }
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), n = n, w = w)
  }
  df <- do.call(rbind, rows)

  res <- r4_run_kv(
    '
xtset id t
gen double dw = D.w

xtabond n D.w, lags(1)
display "KV:ab_d_l1=" %21.15g _b[L1.n]
display "KV:ab_d_w=" %21.15g _b[D1.w]
predict double p_xb, xb
predict double p_diff, xb diff

xtabond n dw, lags(1)
display "KV:ab_m_l1=" %21.15g _b[L1.n]
display "KV:ab_m_w=" %21.15g _b[dw]
predict double m_xb, xb
predict double m_diff, xb diff
gen double e_xb = abs(p_xb - m_xb)
gen double e_df = abs(p_diff - m_diff)
summarize e_xb, meanonly
display "KV:max_exb=" %21.15g r(max)
summarize e_df, meanonly
display "KV:max_edf=" %21.15g r(max)

xtdpd n L.n D.w, dgmmiv(n, lagrange(2 3)) div(D.w)
display "KV:dpd_d_w=" %21.15g _b[D1.w]
xtdpd n L.n dw, dgmmiv(n, lagrange(2 3)) div(dw)
display "KV:dpd_m_w=" %21.15g _b[dw]

xtdpdsys n D.w, lags(1)
display "KV:sys_d_w=" %21.15g _b[D1.w]
xtdpdsys n dw, lags(1)
display "KV:sys_m_w=" %21.15g _b[dw]
',
    df = df
  )
  expect_equal(as.numeric(res$kv$ab_d_l1), as.numeric(res$kv$ab_m_l1), tolerance = 1e-8)
  expect_equal(as.numeric(res$kv$ab_d_w), as.numeric(res$kv$ab_m_w), tolerance = 1e-8)
  expect_lt(as.numeric(res$kv$max_exb), 1e-8)
  expect_lt(as.numeric(res$kv$max_edf), 1e-8)
  expect_equal(as.numeric(res$kv$dpd_d_w), as.numeric(res$kv$dpd_m_w), tolerance = 1e-8)
  expect_equal(as.numeric(res$kv$sys_d_w), as.numeric(res$kv$sys_m_w), tolerance = 1e-8)
  expect_match(res$output, "D1\\.")

  # Disallowed D. / TS prefixes
  r4_expect_rc("xtset id t\nxtabond D.n w, lags(1)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtabond n, lags(1) pre(D.w)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtdpd n L.n w, dgmmiv(D.n, lagrange(2 3))", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtvar n D.w, lags(1)", df = df, expected_rc = 198L)
})

# ===========================================================================
# 2. drop / keep panel-time synchronization
# ===========================================================================
test_that("round4: dropping panelvar clears both panel and time declarations; dropping timevar keeps panelvar", {
  df <- data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4), y = rnorm(12), x = rnorm(12))

  # Dropping id clears both panelvar and timevar
  res_drop_p <- r4_run_kv(
    '
xtset id t
drop id
capture noisily xtset
display "KV:rc_xt=" _rc
capture noisily tsset
display "KV:rc_ts=" _rc
',
    df = df
  )
  expect_equal(as.integer(res_drop_p$kv$rc_xt), 459L)
  expect_equal(as.integer(res_drop_p$kv$rc_ts), 459L)

  # keep without id clears both panelvar and timevar
  res_keep <- r4_run_kv(
    '
xtset id t
keep t y x
capture noisily tsset
display "KV:rc_ts=" _rc
',
    df = df
  )
  expect_equal(as.integer(res_keep$kv$rc_ts), 459L)

  # Dropping t alone keeps panel-only xtset id
  res_drop_t <- r4_run_kv(
    '
xtset id t
drop t
xtdescribe
display "KV:ng=" r(N)
',
    df = df
  )
  expect_match(res_drop_t$output, "id:")
  expect_equal(as.integer(res_drop_t$kv$ng), 4L)
})

# ===========================================================================
# 3. Unified XT builtin registration and dispatch
# ===========================================================================
test_that("round4: full names and abbreviations of XT summary/explore commands dispatch identically", {
  set.seed(403)
  df <- data.frame(
    id = rep(1:10, each = 4),
    t = rep(1:4, 10),
    y = as.integer(runif(40) > 0.5),
    g = rep(1:2, 20),
    x = rnorm(40)
  )
  res <- r4_run_kv(
    '
xtset id t
xtsum x
display "KV:n1=" r(N)
xtsummarize x
display "KV:n2=" r(N)
xtsumm x
xtsu x
xttab g
xttabulate g
xttabul g
xtta g
xttr g
xtdes
xtlogit y x, re intpoints(5) nolog
quadc 5 7
xtda, be clear
',
    df = df
  )
  expect_equal(as.integer(res$kv$n1), 40L)
  expect_equal(as.integer(res$kv$n2), 40L)
  expect_match(res$output, "Quadrature check")
})

# ===========================================================================
# 4. xtreg, fe absorb() predict decomposition + r(110)/r(198) guards
# ===========================================================================
test_that("round4: xtreg, fe absorb() predict matches exact u/d/e decomposition and guards invalid stats/overwrites", {
  set.seed(404)
  N <- 25L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 1.0)
    for (t in seq_len(T_len)) {
      grp <- ((i + t) %% 4L) + 1L
      d_eff <- c(-0.8, 0.2, 0.9, -0.3)[grp]
      x1 <- rnorm(1) + 0.3 * grp
      y <- 1.5 + 0.8 * x1 + u + d_eff + rnorm(1, 0, 0.4)
      rows[[length(rows) + 1L]] <- data.frame(id = i, t = t, grp = grp, x1 = x1, y = y)
    }
  }
  df <- do.call(rbind, rows)

  res <- r4_run_kv(
    '
xtset id t
xtreg y x1, fe absorb(grp)
estimates store m_abs
predict double xb, xb
predict double u_hat, u
predict double d_hat, d
predict double xbu_hat, xbu
predict double xbd_hat, xbd
predict double e_hat, e
predict double ue_hat, ue
gen double err_tot = abs(xb + u_hat + d_hat + e_hat - y)
gen double err_xbu = abs(xbu_hat - (xb + u_hat))
gen double err_xbd = abs(xbd_hat - (xb + d_hat))
gen double err_ue  = abs(ue_hat - (u_hat + e_hat))
summarize err_tot, meanonly
display "KV:err_tot=" %21.15g r(max)
summarize err_xbu, meanonly
display "KV:err_xbu=" %21.15g r(max)
summarize err_xbd, meanonly
display "KV:err_xbd=" %21.15g r(max)
summarize err_ue, meanonly
display "KV:err_ue=" %21.15g r(max)

regress y x1
estimates restore m_abs
predict double u2, u
predict double d2, d
gen double err_u2 = abs(u2 - u_hat)
gen double err_d2 = abs(d2 - d_hat)
summarize err_u2, meanonly
display "KV:err_u2=" %21.15g r(max)
summarize err_d2, meanonly
display "KV:err_d2=" %21.15g r(max)
',
    df = df
  )
  expect_lt(as.numeric(res$kv$err_tot), 1e-8)
  expect_lt(as.numeric(res$kv$err_xbu), 1e-8)
  expect_lt(as.numeric(res$kv$err_xbd), 1e-8)
  expect_lt(as.numeric(res$kv$err_ue), 1e-8)
  expect_lt(as.numeric(res$kv$err_u2), 1e-10)
  expect_lt(as.numeric(res$kv$err_d2), 1e-10)

  # Invalid predict stats on linear XT -> r(198)
  r4_expect_rc("xtset id t\nxtreg y x1, fe\npredict z, m", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtreg y x1, fe\npredict z, te", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtreg y x1, fe\npredict z, d", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtreg y x1, fe\npredict z, xbd", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtgls y x1\npredict z, u", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtpcse y x1\npredict z, e", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtrc y x1\npredict z, xbu", df = df, expected_rc = 198L)

  # Existing variable overwrite guards -> r(110) in nonlinear & dynamic predict
  df$yb <- as.integer(df$y > median(df$y))
  df$yo <- as.integer(cut(df$y, breaks = quantile(df$y, c(0, 1/3, 2/3, 1)), include.lowest = TRUE))
  r4_expect_rc("xtset id t\nxtgee y x1, family(gaussian) nolog\npredict x1, xb", df = df, expected_rc = 110L)
  r4_expect_rc("xtset id t\nxtlogit yb x1, re intpoints(5) nolog\npredict x1, xb", df = df, expected_rc = 110L)
  r4_expect_rc("xtset id t\nxtlogit yb x1, fe nolog\npredict x1, xb", df = df, expected_rc = 110L)
  r4_expect_rc("xtset id t\nxtologit yo x1, intpoints(5) nolog\npredict x1, xb", df = df, expected_rc = 110L)
  r4_expect_rc("xtset id t\nxtabond y x1, lags(1)\npredict x1, xb", df = df, expected_rc = 110L)
})

# ===========================================================================
# 5. level(#) propagation, c(level) restoration, replay, xtrc offset, xthtaylor vce
# ===========================================================================
test_that("round4: level(90) propagates across XT commands/replays and restores c(level)", {
  set.seed(405)
  N <- 30L
  T_len <- 5L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.5)
    z_ti <- rnorm(1)
    grp <- i %% 2L
    for (t in seq_len(T_len)) {
      z1 <- rnorm(1)
      x1 <- 0.7 * z1 + rnorm(1)
      off <- rnorm(1, 0, 0.3)
      y <- 1.0 + 0.8 * x1 + 0.5 * z_ti + off + u + rnorm(1, 0, 0.5)
      yb <- as.integer(0.3 + 0.7 * x1 + u + rnorm(1) > 0)
      yo <- pmin(pmax(floor(1.5 + 0.6 * x1 + u + rnorm(1)), 1L), 3L)
      yc <- rpois(1, exp(0.5 + 0.3 * x1 + 0.2 * u))
      yt <- pmax(0, y)
      ts <- max(0.05, rexp(1, exp(-0.8 + 0.3 * x1 + 0.2 * u)))
      sel <- as.integer(0.4 + 0.5 * x1 + 0.4 * grp + rnorm(1) > 0)
      yhk <- if (sel == 1L) y else NA_real_
      rows[[length(rows) + 1L]] <- data.frame(
        id = i, t = t, z1 = z1, x1 = x1, z_ti = z_ti, grp = grp, off = off,
        y = y, yb = yb, yo = yo, yc = yc, yt = yt,
        ts = ts, ds = 1L, s_hk = sel, yhk = yhk
      )
    }
  }
  df <- do.call(rbind, rows)
  z_ratio <- qnorm(0.95) / qnorm(0.975)

  check_cmd <- function(cmd_base, replay_cmd = NULL) {
    cmd_90 <- if (grepl(",", cmd_base, fixed = TRUE)) {
      paste(cmd_base, "level(90)")
    } else {
      paste0(cmd_base, ", level(90)")
    }
    rep_part <- if (!is.null(replay_cmd)) {
      sprintf(
        '\n%s\nmatrix T_rp = r(table)\ndisplay "KV:rp_lvl=" r(level)\ndisplay "KV:rp_w=" %%21.15g (T_rp[6,1] - T_rp[5,1])\n',
        replay_cmd
      )
    } else {
      ""
    }
    res <- r4_run_kv(
      sprintf(
        '
xtset id t
stset ts, failure(ds)
%s
matrix T95 = r(table)
display "KV:w95=" %%21.15g (T95[6,1] - T95[5,1])
%s
matrix T90 = r(table)
display "KV:lvl=" r(level)
display "KV:clvl=" c(level)
display "KV:w90=" %%21.15g (T90[6,1] - T90[5,1])
%s
',
        cmd_base, cmd_90, rep_part
      ),
      df = df
    )
    expect_equal(as.numeric(res$kv$lvl), 90, info = cmd_base)
    expect_equal(as.numeric(res$kv$clvl), 95, info = cmd_base)
    w95 <- as.numeric(res$kv$w95)
    w90 <- as.numeric(res$kv$w90)
    expect_gt(w95, 0, label = cmd_base)
    expect_equal(w90 / w95, z_ratio, tolerance = 1e-2, info = cmd_base)
    if (!is.null(replay_cmd)) {
      expect_equal(as.numeric(res$kv$rp_lvl), 90, info = replay_cmd)
      expect_equal(as.numeric(res$kv$rp_w) / w95, z_ratio, tolerance = 1e-2, info = replay_cmd)
    }
  }

  check_cmd("xtreg y x1, re", "xtreg, theta level(90)")
  check_cmd("xtgls y x1")
  check_cmd("xtpcse y x1")
  check_cmd("xtrc y x1")
  check_cmd("xtivreg y (x1 = z1), re")
  check_cmd("xthtaylor y x1 z_ti, endog(x1)")
  check_cmd("xtfrontier y x1, ti", "xtfrontier, level(90)")
  check_cmd("xtabond y x1, lags(1)")
  check_cmd("xtvar y x1, lags(1)")
  check_cmd("xtgee y x1, family(gaussian) nolog", "xtgee, level(90)")
  check_cmd("xtlogit yb x1, re intpoints(5) nolog", "xtlogit, level(90)")
  check_cmd("xtlogit yb x1, pa nolog", "xtlogit, level(90)")
  check_cmd("xtologit yo x1, intpoints(5) nolog", "xtologit, level(90)")
  check_cmd("xtmlogit yo x1, re intpoints(5) nolog", "xtmlogit, level(90)")
  check_cmd("xtpoisson yc x1, re nolog", "xtpoisson, level(90)")
  check_cmd("xtnbreg yc x1, re nolog", "xtnbreg, level(90)")
  check_cmd("xttobit yt x1, ll(0) intpoints(5) nolog", "xttobit, level(90)")
  check_cmd("xtstreg x1, distribution(exponential) nohr intpoints(5) nolog", "xtstreg, nohr level(90)")
  res_st_hr <- r4_run_kv(
    '
xtset id t
stset ts, failure(ds)
xtstreg x1, distribution(exponential) intpoints(5) nolog
display "KV:sep=1"
xtstreg, nohr level(90)
',
    df = df
  )
  st_parts <- strsplit(res_st_hr$output, "KV:sep=1", fixed = TRUE)[[1]]
  expect_match(st_parts[1], "Haz\\. ratio")
  expect_match(st_parts[2], "Coefficient")
  expect_match(st_parts[2], "90% conf\\. interval")
  check_cmd("xtheckman yhk x1, select(s_hk = x1 grp) intpoints(5) nolog")

  # Invalid level() -> r(198)
  r4_expect_rc("xtset id t\nxtreg y x1, re level(5)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtlogit yb x1, re level(100)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxttobit yt x1, ll(0) level(9)", df = df, expected_rc = 198L)

  # xtrc offset() parity & predict nooffset
  res_off <- r4_run_kv(
    '
xtset id t
xtrc y x1, offset(off)
display "KV:off_e=" e(offset)
display "KV:b1_off=" %21.15g _b[x1]
predict double px, xb
predict double px0, xb nooffset
gen double pd = abs((px - px0) - off)
summarize pd, meanonly
display "KV:max_pd=" %21.15g r(max)
gen double y_adj = y - off
xtrc y_adj x1
display "KV:b1_adj=" %21.15g _b[x1]
',
    df = df
  )
  expect_equal(res_off$kv$off_e, "off")
  expect_equal(as.numeric(res_off$kv$b1_off), as.numeric(res_off$kv$b1_adj), tolerance = 1e-8)
  expect_lt(as.numeric(res_off$kv$max_pd), 1e-8)

  # xthtaylor vce() validation
  r4_run_kv("xtset id t\nxthtaylor y x1 z_ti, endog(x1) vce(conventional)", df = df)
  r4_expect_rc("xtset id t\nxthtaylor y x1 z_ti, endog(x1) vce(robust)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxthtaylor y x1 z_ti, endog(x1) vce(foobar)", df = df, expected_rc = 198L)

  # Replay rejects estimation options with r(198)
  r4_expect_rc("xtset id t\nxtreg y x1, re\nxtreg, fe", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxttobit yt x1, ll(0) intpoints(5) nolog\nxttobit, ll(1)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nstset ts, failure(ds)\nxtstreg x1, dist(exp) intpoints(5) nolog\nxtstreg, intpoints(7)", df = df, expected_rc = 198L)
  r4_expect_rc("xtset id t\nxtfrontier y x1, ti\nxtfrontier, tvd", df = df, expected_rc = 198L)
})

# ===========================================================================
# 6. Multi-model irf graph namelist splitting and level()
# ===========================================================================
test_that("round4: irf graph handles multi-model irf(m1 m2) namelist and errors on missing set", {
  set.seed(406)
  N <- 35L
  T_len <- 5L
  rows <- list()
  for (i in seq_len(N)) {
    y <- cumsum(rnorm(T_len))
    x <- cumsum(rnorm(T_len))
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, x = x)
  }
  df <- do.call(rbind, rows)

  res <- r4_run_kv(
    '
xtset id t
xtvar y x, lags(1)
irf create m1, step(4)
xtvar y x, lags(1) fd
irf create m2, step(4)
irf graph oirf, irf(m1 m2) impulse(y) response(x) level(90)
graph export "multi-irf.svg", replace
',
    df = df
  )
  svg_path <- file.path(res$workdir, "multi-irf.svg")
  expect_true(file.exists(svg_path))
  svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  expect_match(svg, "m1, y, x")
  expect_match(svg, "m2, y, x")

  r4_expect_rc(
    '
xtset id t
xtvar y x, lags(1)
irf create m1, step(4)
irf graph oirf, irf(m1 bogus)
',
    df = df,
    expected_rc = 111L
  )
})
