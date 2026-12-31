# Round-3 PR review regression tests and pure-R numerical oracles for [XT].

r3_dump_mat <- function(mat_expr, tag) {
  sprintf(
    '
matrix __R3M = %s
local __r3nr = rowsof(__R3M)
local __r3nc = colsof(__R3M)
display "KV:%s_nrow=" %%21.15g `__r3nr\'
display "KV:%s_ncol=" %%21.15g `__r3nc\'
forvalues __r3i = 1/`__r3nr\' {
  forvalues __r3j = 1/`__r3nc\' {
    display "KV:%s_`__r3i\'_`__r3j\'=" %%21.15g __R3M[`__r3i\', `__r3j\']
  }
}
',
    mat_expr, tag, tag, tag
  )
}

r3_parse_mat <- function(kv, tag) {
  nr <- as.integer(kv[[paste0(tag, "_nrow")]])
  nc <- as.integer(kv[[paste0(tag, "_ncol")]])
  m <- matrix(NA_real_, nrow = nr, ncol = nc)
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      m[i, j] <- suppressWarnings(as.numeric(kv[[sprintf("%s_%d_%d", tag, i, j)]]))
    }
  }
  m
}

r3_run_kv <- function(stata_code, df = NULL, data = character(), env = parent.frame()) {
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

r3_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r3_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
  res
}

r3_logsumexp <- function(v) {
  mx <- max(v)
  mx + log(sum(exp(v - mx)))
}

r3_distinct_perms <- function(vals) {
  vals <- sort(vals)
  out <- list(vals)
  n <- length(vals)
  repeat {
    i <- n - 1L
    while (i >= 1L && vals[i] >= vals[i + 1L]) i <- i - 1L
    if (i < 1L) break
    j <- n
    while (vals[j] <= vals[i]) j <- j - 1L
    tmp <- vals[i]; vals[i] <- vals[j]; vals[j] <- tmp
    if (i + 1L < n) vals[(i + 1L):n] <- rev(vals[(i + 1L):n])
    out[[length(out) + 1L]] <- vals
  }
  out
}

# ===========================================================================
# 1. P0.1: xtivreg TS terms + post-estimation vars + estat summarize + margins
# ===========================================================================
test_that("round3 P0.1: xtivreg TS terms survive post-estimation vars in estat summarize and margins", {
  set.seed(301)
  N <- 25L
  T_len <- 7L
  rows <- list()
  for (i in seq_len(N)) {
    u_i <- rnorm(1, 0, 0.7)
    x1 <- rnorm(T_len, 2, 1.2)
    z1 <- rnorm(T_len, 0, 1.0)
    e <- rnorm(T_len, 0, 0.5)
    w <- 0.6 * z1 + 0.4 * x1 + 0.5 * e + rnorm(T_len, 0, 0.4)
    y <- 1.0 + 0.8 * w + 0.5 * c(NA, x1[-T_len]) + u_i + e
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, x1 = x1, w = w, z1 = z1)
  }
  df <- do.call(rbind, rows)
  df$y[is.na(df$y)] <- 0.0

  # Compute expected L1.x1 / D.y / D.w / D.x1 means & sds on valid estimation sample
  df$lx1 <- ave(df$x1, df$id, FUN = function(v) c(NA, v[-length(v)]))
  df$l2x1 <- ave(df$x1, df$id, FUN = function(v) c(NA, NA, v[-c(length(v) - 1L, length(v))]))
  fe_ok <- complete.cases(df$y, df$w, df$lx1, df$l2x1, df$z1)
  exp_lx1_mean <- mean(df$lx1[fe_ok])
  exp_lx1_sd <- sd(df$lx1[fe_ok])

  df$dy <- ave(df$y, df$id, FUN = function(v) c(NA, diff(v)))
  df$dw <- ave(df$w, df$id, FUN = function(v) c(NA, diff(v)))
  df$dx1 <- ave(df$x1, df$id, FUN = function(v) c(NA, diff(v)))
  df$dz1 <- ave(df$z1, df$id, FUN = function(v) c(NA, diff(v)))
  fd_ok <- complete.cases(df$dy, df$dw, df$dx1, df$dz1)
  exp_dy_mean <- mean(df$dy[fd_ok])
  exp_dy_sd <- sd(df$dy[fd_ok])
  exp_dx1_mean <- mean(df$dx1[fd_ok])

  script <- paste0(
    '
xtset id t
xtivreg y L.x1 (w = L2.x1 z1), fe
predict yhat, xb
gen junk = 999
display "KV:b_lx1=" %21.15g _b[L1.x1]
estat summarize
',
    r3_dump_mat("r(stats)", "S_fe"),
    '
display "KV:S_fe_r2=" "ok"
margins, dydx(L1.x1)
',
    r3_dump_mat("r(b)", "M_fe"),
    '
xtivreg y x1 (w = z1), fd
gen junk2 = -888
estat summarize
',
    r3_dump_mat("r(stats)", "S_fd")
  )
  res <- r3_run_kv(script, df = df)
  S_fe <- r3_parse_mat(res$kv, "S_fe")
  # Row 1: y, Row 2: w, Row 3: L1.x1
  expect_equal(S_fe[3L, 1L], exp_lx1_mean, tolerance = 1e-6)
  expect_equal(S_fe[3L, 2L], exp_lx1_sd, tolerance = 1e-6)
  expect_true(abs(S_fe[3L, 1L] - 999) > 100)
  M_fe <- r3_parse_mat(res$kv, "M_fe")
  expect_equal(M_fe[1L, 1L], as.numeric(res$kv$b_lx1), tolerance = 1e-5)

  S_fd <- r3_parse_mat(res$kv, "S_fd")
  # Row 1: D.y, Row 2: D1.w, Row 3: D1.x1
  expect_equal(S_fd[1L, 1L], exp_dy_mean, tolerance = 1e-6)
  expect_equal(S_fd[1L, 2L], exp_dy_sd, tolerance = 1e-6)
  expect_equal(S_fd[3L, 1L], exp_dx1_mean, tolerance = 1e-6)
  expect_true(abs(S_fd[3L, 1L] - (-888)) > 100)
})

# ===========================================================================
# 2. P0.2: xtmlogit predict ..., scores (RE & FE equation-level scores)
# ===========================================================================
test_that("round3 P0.2: xtmlogit predict, scores yields exact equation-level scores", {
  set.seed(302)
  N <- 45L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u1 <- rnorm(1, 0, 0.5)
    u2 <- rnorm(1, 0, 0.5)
    x1 <- rnorm(T_len)
    x2 <- rnorm(T_len)
    y <- integer(T_len)
    for (t in seq_len(T_len)) {
      l <- c(0, 0.4 + 0.7 * x1[t] - 0.3 * x2[t] + u1, -0.2 - 0.5 * x1[t] + 0.6 * x2[t] + u2)
      p <- exp(l - r3_logsumexp(l))
      y[t] <- sample(1:3, 1L, prob = p)
    }
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, x1 = x1, x2 = x2)
  }
  df <- do.call(rbind, rows)

  script <- paste0(
    '
xtset id t
xtmlogit y x1 x2, re intmethod(mvaghermite) intpoints(7) nolog
predict sc*, scores
display "KV:re_sc1_x1=" %21.15g 0
gen double g11 = sc1 * x1
gen double g12 = sc1 * x2
gen double g21 = sc2 * x1
gen double g22 = sc2 * x2
gen double g1c = sc1
gen double g2c = sc2
summarize g11, meanonly
display "KV:re_g11=" %21.15g r(sum)
summarize g12, meanonly
display "KV:re_g12=" %21.15g r(sum)
summarize g21, meanonly
display "KV:re_g21=" %21.15g r(sum)
summarize g22, meanonly
display "KV:re_g22=" %21.15g r(sum)
summarize g1c, meanonly
display "KV:re_g1c=" %21.15g r(sum)
summarize g2c, meanonly
display "KV:re_g2c=" %21.15g r(sum)
drop sc1 sc2 g11 g12 g21 g22 g1c g2c

capture noisily predict only1, scores
display "KV:rc102=" _rc
capture noisily predict t1 t2 t3, scores
display "KV:rc103=" _rc

xtmlogit y x1 x2, re intmethod(ghermite) intpoints(7) nolog
predict sg*, scores
gen double sg1_diff = abs(sg1 - sg2)
summarize sg1_diff, meanonly
display "KV:gh_diff=" %21.15g r(mean)
gen double hg11 = sg1 * x1
gen double hg21 = sg2 * x1
summarize hg11, meanonly
display "KV:gh_g11=" %21.15g r(sum)
summarize hg21, meanonly
display "KV:gh_g21=" %21.15g r(sum)
drop sg1 sg2 sg1_diff hg11 hg21

xtmlogit y x1 x2, fe baseoutcome(1) nolog
predict sf*, scores
',
    r3_dump_mat("e(b)", "b_fe"),
    '
export delimited id t y x1 x2 sf1 sf2 using "fe_scores.csv", replace
'
  )
  res <- r3_run_kv(script, df = df)
  expect_equal(as.integer(res$kv$rc102), 102L)
  expect_equal(as.integer(res$kv$rc103), 103L)
  # MLE FOCs for RE mvaghermite
  for (nm in c("re_g11", "re_g12", "re_g21", "re_g22", "re_g1c", "re_g2c")) {
    expect_lt(abs(as.numeric(res$kv[[nm]])), 1e-2)
  }
  # RE ghermite produces distinct equations and near-zero FOCs
  expect_gt(as.numeric(res$kv$gh_diff), 0.05)
  expect_lt(abs(as.numeric(res$kv$gh_g11)), 1e-2)
  expect_lt(abs(as.numeric(res$kv$gh_g21)), 1e-2)

  # Exact R conditional permutation oracle check for FE scores
  fe_df <- read.csv(file.path(res$workdir, "fe_scores.csv"))
  b_fe <- as.numeric(r3_parse_mat(res$kv, "b_fe"))
  # base outcome is outcome 1 (most frequent or smallest); detect from b_fe length
  b1 <- b_fe[1:2]
  b2 <- b_fe[3:4]
  fe_keep <- !is.na(fe_df$sf1)
  sub <- fe_df[fe_keep, ]
  # Panel sums must vanish identically
  p1 <- tapply(sub$sf1, sub$id, sum)
  p2 <- tapply(sub$sf2, sub$id, sum)
  expect_lt(max(abs(p1)), 1e-8)
  expect_lt(max(abs(p2)), 1e-8)
  # FOCs vanish
  expect_lt(abs(sum(sub$sf1 * sub$x1)), 1e-4)
  expect_lt(abs(sum(sub$sf2 * sub$x2)), 1e-4)
  # Pointwise check against exact permutation oracle (using base = min outcome = 1)
  for (pid in unique(sub$id)) {
    pdat <- sub[sub$id == pid, ]
    perms <- r3_distinct_perms(pdat$y)
    X <- as.matrix(pdat[, c("x1", "x2")])
    eta <- cbind(0, X %*% b1, X %*% b2)
    lp <- vapply(perms, function(pm) sum(eta[cbind(seq_along(pm), pm)]), numeric(1))
    w <- exp(lp - r3_logsumexp(lp))
    for (ti in seq_len(nrow(pdat))) {
      cp1 <- sum(w[vapply(perms, function(pm) pm[ti] == 2L, logical(1))])
      cp2 <- sum(w[vapply(perms, function(pm) pm[ti] == 3L, logical(1))])
      expect_equal(pdat$sf1[ti], as.numeric(pdat$y[ti] == 2L) - cp1, tolerance = 1e-7)
      expect_equal(pdat$sf2[ti], as.numeric(pdat$y[ti] == 3L) - cp2, tolerance = 1e-7)
    }
  }
})

# ===========================================================================
# 3. P0.3: Custom XT margins handlers (dydx, at, post, level, atmeans, errors)
# ===========================================================================
test_that("round3 P0.3: custom XT margins validate options and support dydx/at/post/level/atmeans", {
  set.seed(303)
  N <- 40L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.5)
    grp <- i %% 2L
    catv <- ((i - 1L) %% 3L) + 1L # non-0/1 factor: {1, 2, 3}
    x1 <- rnorm(T_len)
    y_bin <- as.integer(0.2 + 0.6 * x1 + 0.4 * grp + u + rnorm(T_len) > 0)
    y_cnt <- rpois(T_len, exp(0.5 + 0.3 * x1 + 0.2 * (catv == 2L) + 0.5 * (catv == 3L) + 0.3 * u))
    y_tob <- pmax(0, 1.0 + 0.8 * x1 + 0.5 * (catv == 2L) + 1.0 * (catv == 3L) + u + rnorm(T_len, 0, 0.7))
    y_ml <- sample(1:3, T_len, replace = TRUE)
    t_s <- rexp(T_len, exp(-1.0 + 0.3 * x1 + 0.2 * u))
    d_s <- rep(1L, T_len)
    sel <- as.integer(0.4 + 0.5 * x1 + 0.4 * grp + rnorm(T_len) > 0)
    y_hk <- ifelse(sel == 1L, 2.0 + 0.7 * x1 + u + rnorm(T_len, 0, 0.5), NA_real_)
    rows[[i]] <- data.frame(
      id = i, t = seq_len(T_len), grp = grp, cat = catv, x1 = x1,
      y_bin = y_bin, y_cnt = y_cnt, y_tob = y_tob, y_ml = y_ml,
      t_s = pmax(t_s, 0.05), d_s = d_s, s_hk = sel, y_hk = y_hk
    )
  }
  df <- do.call(rbind, rows)

  # xtmlogit margins: dydx(), at(), post, level(90), unknown opt -> r(198)
  res_ml <- r3_run_kv(
    paste0(
      '
xtset id t
xtmlogit y_ml x1, re intpoints(5) nolog
margins, dydx(x1) predict(pu0 outcome(2)) level(90)
display "KV:lvl=" r(level)
',
      r3_dump_mat("r(b)", "ml_b"),
      r3_dump_mat("r(V)", "ml_v"),
      '
margins, at(x1=(-1 1)) predict(pu0 outcome(2)) post
display "KV:ecmd=" e(cmd)
xtmlogit y_ml x1, re intpoints(5) nolog
capture noisily margins, foobar
display "KV:bad_rc=" _rc
'
    ),
    df = df
  )
  expect_equal(as.numeric(res_ml$kv$lvl), 90)
  expect_true(is.finite(r3_parse_mat(res_ml$kv, "ml_b")[1L, 1L]))
  expect_gt(r3_parse_mat(res_ml$kv, "ml_v")[1L, 1L], 0)
  expect_equal(res_ml$kv$ecmd, "margins")
  expect_equal(as.integer(res_ml$kv$bad_rc), 198L)

  # xtnbreg / xttobit: non-0/1 factor {1,2,3}, single-var label, post, atmeans, unknown opt -> r(198)
  res_cc <- r3_run_kv(
    paste0(
      '
xtset id t
xttobit y_tob x1 i.cat, ll(0) intpoints(7) nolog
margins, dydx(cat)
display "KV:tob_fac_cols=" colsof(r(b))
',
      r3_dump_mat("r(b)", "tob_fac"),
      '
local cn : colnames r(b)
display "KV:tob_cn=`cn\'"
margins, dydx(x1)
local cn1 : colnames r(b)
display "KV:tob_cn1=`cn1\'"
margins, dydx(x1) atmeans post
display "KV:tob_ecmd=" e(cmd)
xttobit y_tob x1 i.cat, ll(0) intpoints(7) nolog
capture noisily margins, over(cat)
display "KV:tob_bad=" _rc
'
    ),
    df = df
  )
  expect_equal(as.integer(res_cc$kv$tob_fac_cols), 2L)
  expect_match(res_cc$kv$tob_cn, "2\\.cat")
  expect_match(res_cc$kv$tob_cn, "3\\.cat")
  expect_true(all(abs(as.numeric(r3_parse_mat(res_cc$kv, "tob_fac"))) > 1e-4))
  expect_equal(trimws(res_cc$kv$tob_cn1), "x1")
  expect_equal(res_cc$kv$tob_ecmd, "margins")
  expect_equal(as.integer(res_cc$kv$tob_bad), 198L)

  # xtlogit, re: margins grp, dydx(x1) keeps grp levels; post; unknown opt -> r(198)
  res_nl <- r3_run_kv(
    '
xtset id t
xtlogit y_bin x1 i.grp, re intpoints(7) nolog
margins grp, dydx(x1)
display "KV:nl_cols=" colsof(r(b))
local nlcn : colnames r(b)
display "KV:nl_cn=`nlcn\'"
margins, post
display "KV:nl_ecmd=" e(cmd)
xtlogit y_bin x1 i.grp, re intpoints(7) nolog
capture noisily margins, foobar
display "KV:nl_bad=" _rc
',
    df = df
  )
  expect_equal(as.integer(res_nl$kv$nl_cols), 2L)
  expect_match(res_nl$kv$nl_cn, "0\\.grp#x1")
  expect_match(res_nl$kv$nl_cn, "1\\.grp#x1")
  expect_equal(res_nl$kv$nl_ecmd, "margins")
  expect_equal(as.integer(res_nl$kv$nl_bad), 198L)

  # xtstreg: multiple at() clauses accumulate; post; unknown opt -> r(198)
  res_st <- r3_run_kv(
    '
xtset id t
stset t_s, failure(d_s)
xtstreg x1, distribution(exponential) intpoints(7) nolog
margins, at(x1=0) at(x1=2)
display "KV:st_cols=" colsof(r(b))
margins, at(x1=0) at(x1=2) post
display "KV:st_ecmd=" e(cmd)
xtstreg x1, distribution(exponential) intpoints(7) nolog
capture noisily margins, foobar
display "KV:st_bad=" _rc
',
    df = df
  )
  expect_equal(as.integer(res_st$kv$st_cols), 2L)
  expect_equal(res_st$kv$st_ecmd, "margins")
  expect_equal(as.integer(res_st$kv$st_bad), 198L)

  # xtheckman: post, level(90), unknown opt -> r(198)
  res_hk <- r3_run_kv(
    '
xtset id t
xtheckman y_hk x1, select(s_hk = x1 grp) intpoints(5) nolog
margins, level(90) post
display "KV:hk_lvl=" r(level)
display "KV:hk_ecmd=" e(cmd)
xtheckman y_hk x1, select(s_hk = x1 grp) intpoints(5) nolog
capture noisily margins, foobar
display "KV:hk_bad=" _rc
',
    df = df
  )
  expect_equal(as.numeric(res_hk$kv$hk_lvl), 90)
  expect_equal(res_hk$kv$hk_ecmd, "margins")
  expect_equal(as.integer(res_hk$kv$hk_bad), 198L)
})

# ===========================================================================
# 4. P1.1: xtunitroot fisher calendar gap alignment & drift validation
# ===========================================================================
test_that("round3 P1.1: xtunitroot fisher respects interior time gaps and validates drift", {
  set.seed(304)
  N <- 10L
  T_len <- 16L
  rows <- list()
  for (i in seq_len(N)) {
    y <- numeric(T_len)
    y[1] <- rnorm(1)
    for (t in 2:T_len) y[t] <- 0.65 * y[t - 1] + rnorm(1)
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y)
  }
  df <- do.call(rbind, rows)
  # Create interior gaps in every panel
  df_gap <- df[!(df$t %in% c(6L, 11L)), ]
  # Same gaps packed as contiguous periods (should differ!)
  df_pack <- df_gap
  df_pack$t <- ave(df_pack$t, df_pack$id, FUN = seq_along)

  # Pure-R gap-aware ADF drift oracle
  pvals <- numeric(N)
  for (i in seq_len(N)) {
    sub <- df_gap[df_gap$id == i, ]
    grid <- rep(NA_real_, T_len)
    grid[sub$t] <- sub$y
    dy <- c(NA_real_, diff(grid))
    yl <- c(NA_real_, grid[-T_len])
    ok <- is.finite(dy) & is.finite(yl)
    fit <- lm(dy[ok] ~ yl[ok])
    tstat <- summary(fit)$coefficients[2L, 3L]
    pvals[i] <- pt(tstat, df = fit$df.residual)
  }
  exp_P <- -2 * sum(log(pvals))
  exp_Z <- sum(qnorm(pvals)) / sqrt(N)

  res_g <- r3_run_kv(
    '
xtset id t
xtunitroot fisher y, dfuller drift lags(0)
display "KV:P_gap=" %21.15g r(P)
display "KV:Z_gap=" %21.15g r(Z)
xtunitroot fisher y, pperron lags(1)
display "KV:PP_gap=" %21.15g r(P)
',
    df = df_gap
  )
  res_p <- r3_run_kv(
    '
xtset id t
xtunitroot fisher y, dfuller drift lags(0)
display "KV:P_pack=" %21.15g r(P)
xtunitroot fisher y, pperron lags(1)
display "KV:PP_pack=" %21.15g r(P)
',
    df = df_pack
  )
  expect_equal(as.numeric(res_g$kv$P_gap), exp_P, tolerance = 1e-6)
  expect_equal(as.numeric(res_g$kv$Z_gap), exp_Z, tolerance = 1e-6)
  expect_gt(abs(as.numeric(res_g$kv$P_gap) - as.numeric(res_p$kv$P_pack)), 1e-2)
  expect_gt(abs(as.numeric(res_g$kv$PP_gap) - as.numeric(res_p$kv$PP_pack)), 1e-2)

  # Invalid drift combinations -> r(198)
  r3_expect_rc("xtset id t\nxtunitroot fisher y, pperron drift lags(0)", df = df, expected_rc = 198L)
  r3_expect_rc("xtset id t\nxtunitroot fisher y, dfuller drift trend lags(0)", df = df, expected_rc = 198L)
  r3_expect_rc("xtset id t\nxtunitroot fisher y, dfuller drift noconstant lags(0)", df = df, expected_rc = 198L)
})

# ===========================================================================
# 5. P1.2: hausman bare vs equation-prefixed matching
# ===========================================================================
test_that("round3 P1.2: hausman matches bare FE and prefixed RE/CRE models", {
  set.seed(305)
  N <- 40L
  T_len <- 5L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.8)
    x1 <- rnorm(T_len) + 0.4 * u
    x2 <- rnorm(T_len)
    y <- 1 + 0.9 * x1 - 0.5 * x2 + u + rnorm(T_len, 0, 0.7)
    yb <- as.integer(y > 1.0)
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y, yb = yb, x1 = x1, x2 = x2)
  }
  df <- do.call(rbind, rows)

  res <- r3_run_kv(
    '
xtset id t
xtlogit yb x1 x2, fe nolog
estimates store fe_logit
xtlogit yb x1 x2, re intpoints(7) nolog
estimates store re_logit
hausman fe_logit re_logit
display "KV:hl_chi2=" %21.15g r(chi2)
display "KV:hl_df=" %21.15g r(df)

xtreg y x1 x2, fe
estimates store fe_reg
xtreg y x1 x2, cre
estimates store cre_reg
hausman fe_reg cre_reg
display "KV:hr_df=" %21.15g r(df)
',
    df = df
  )
  expect_true(is.finite(as.numeric(res$kv$hl_chi2)))
  expect_gt(as.numeric(res$kv$hl_chi2), 0)
  expect_equal(as.integer(res$kv$hl_df), 2L)
  expect_true(as.integer(res$kv$hr_df) >= 1L)
  expect_match(res$output, "\\bx1\\b.*fe_reg|\\bfe_reg\\b.*\\bx1\\b|\\n\\s*x1\\s+\\.872")
  expect_match(res$output, "\\n\\s*x2\\s+-\\.512")
})

# ===========================================================================
# 6. P1.3: Empty-varlist replay & `, pa` delegation guards
# ===========================================================================
test_that("round3 P1.3: replay and , pa delegation never mis-replay or clobber e()", {
  set.seed(306)
  N <- 30L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.6)
    x1 <- rnorm(T_len)
    yb <- as.integer(0.5 * x1 + u + rnorm(T_len) > 0)
    yc <- rpois(T_len, exp(0.4 + 0.3 * x1 + 0.3 * u))
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), yb = yb, yc = yc, x1 = x1)
  }
  df <- do.call(rbind, rows)

  res <- r3_run_kv(
    '
xtset id t
xtprobit yb x1, re intpoints(7) nolog
capture noisily xtgee
display "KV:rc_gee=" _rc
capture noisily xtologit, or
display "KV:rc_olo=" _rc
capture noisily xtlogit, pa
display "KV:rc_lpa=" _rc
display "KV:cmd_after_lpa=" e(cmd)

xtlogit yb x1, re intpoints(7) nolog
xtlogit, or
display "KV:re_or_rc=" 0
capture noisily xtlogit, fe
display "KV:rc_re_to_fe=" _rc
display "KV:model_after_fe=" e(model)

xtlogit yb x1, fe nolog
xtlogit, or
display "KV:fe_or_rc=" 0

xtpoisson yc x1, re nolog
capture noisily xtpoisson, pa
display "KV:rc_ppa=" _rc
display "KV:cmd_after_ppa=" e(cmd)
display "KV:mod_after_ppa=" e(model)

xtnbreg yc x1, re nolog
capture noisily xtnbreg, pa
display "KV:rc_npa=" _rc
display "KV:mod_after_npa=" e(model)
',
    df = df
  )
  expect_equal(as.integer(res$kv$rc_gee), 301L)
  expect_equal(as.integer(res$kv$rc_olo), 301L)
  expect_equal(as.integer(res$kv$rc_lpa), 301L)
  expect_equal(res$kv$cmd_after_lpa, "xtprobit")
  expect_equal(as.integer(res$kv$rc_re_to_fe), 198L)
  expect_equal(res$kv$model_after_fe, "re")
  expect_equal(as.integer(res$kv$rc_ppa), 198L)
  expect_equal(res$kv$cmd_after_ppa, "xtpoisson")
  expect_equal(res$kv$mod_after_ppa, "re")
  expect_equal(as.integer(res$kv$rc_npa), 198L)
  expect_equal(res$kv$mod_after_npa, "re")
})

# ===========================================================================
# 7. P1.4 & P1.5: xttest0, estat mundlak guards + dkraay opt tuning
# ===========================================================================
test_that("round3 P1.4/P1.5: xttest0, estat mundlak guards and dkraay opt tuning", {
  set.seed(307)
  N <- 30L
  T_len <- 12L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.7)
    x1 <- rnorm(T_len)
    x2 <- rnorm(T_len)
    y <- 1 + 0.8 * x1 - 0.3 * x2 + u + rnorm(T_len, 0, 0.5)
    yb <- as.integer(y > 1)
    grp <- ((i - 1L) %% 5L) + 1L
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), grp = grp, y = y, yb = yb, x1 = x1, x2 = x2)
  }
  df <- do.call(rbind, rows)

  res <- r3_run_kv(
    '
xtset id t
xtreg y x1 x2, fe
capture noisily xttest0
display "KV:xtt_fe=" _rc

xtlogit yb x1, re intpoints(5) nolog
capture noisily xttest0
display "KV:xtt_log=" _rc
capture noisily estat mundlak
display "KV:mnd_log=" _rc

xtreg y x1 x2, be
capture noisily estat mundlak
display "KV:mnd_be=" _rc

xtreg y x1 x2, mle
capture noisily estat mundlak
display "KV:mnd_mle=" _rc

xtreg y x1 x2, fe absorb(grp)
capture noisily estat mundlak
display "KV:mnd_abs=" _rc

xtreg y x1 x2, fe vce(dkraay bartlett 2)
display "KV:dk_lag2=" e(hac_lag)
capture noisily estat mundlak
display "KV:mnd_dk=" _rc

xtreg y x1 x2, fe vce(dkraay 2)
display "KV:dk_short=" e(hac_lag)

xtreg y x1 x2, fe vce(dkraay bartlett opt 0.5)
display "KV:dk_opt_lo=" e(hac_lag)
xtreg y x1 x2, fe vce(dkraay bartlett opt 4.0)
display "KV:dk_opt_hi=" e(hac_lag)

xtreg y x1 x2, re sa
display "KV:sa_flag=" e(sa)
xttest0
display "KV:lm_ok=" %21.15g r(lm)
estat mundlak
display "KV:mnd_sa=" %21.15g r(chi2_mundlak)
',
    df = df
  )
  expect_equal(as.integer(res$kv$xtt_fe), 301L)
  expect_equal(as.integer(res$kv$xtt_log), 301L)
  expect_equal(as.integer(res$kv$mnd_log), 321L)
  expect_equal(as.integer(res$kv$mnd_be), 321L)
  expect_equal(as.integer(res$kv$mnd_mle), 321L)
  expect_equal(as.integer(res$kv$mnd_abs), 321L)
  expect_equal(as.integer(res$kv$mnd_dk), 321L)
  expect_equal(as.integer(res$kv$dk_lag2), 2L)
  expect_equal(as.integer(res$kv$dk_short), 2L)
  expect_true(as.integer(res$kv$dk_opt_lo) != as.integer(res$kv$dk_opt_hi))
  # Fixed lag output must NOT claim Newey-West automatic selection
  fixed_out <- r3_run_kv("xtset id t\nxtreg y x1 x2, fe vce(dkraay bartlett 2)", df = df)$output
  expect_false(grepl("Chosen by Newey-West method", fixed_out, fixed = TRUE))
  expect_equal(res$kv$sa_flag, "sa")
  expect_true(is.finite(as.numeric(res$kv$lm_ok)))
  expect_true(is.finite(as.numeric(res$kv$mnd_sa)))
})

# ===========================================================================
# 8. P1.6: RE nonlinear vce(cluster) nesting checks & e(N_clust) / clustvar
# ===========================================================================
test_that("round3 P1.6: RE nonlinear vce(cluster) enforces nesting and reports cluster count", {
  set.seed(308)
  N <- 30L
  T_len <- 4L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.5)
    cl <- ((i - 1L) %% 10L) + 1L # 10 nested clusters
    x1 <- rnorm(T_len)
    yb <- as.integer(0.5 * x1 + u + rnorm(T_len) > 0)
    yo <- pmin(pmax(floor(1.5 + 0.6 * x1 + u + rnorm(T_len)), 1L), 3L)
    yc <- rpois(T_len, exp(0.4 + 0.3 * x1 + 0.3 * u))
    grp <- ((i - 1L) %% 2L)
    sel <- as.integer(0.4 + 0.5 * x1 + 0.4 * grp + rnorm(T_len) > 0)
    yhk <- ifelse(sel == 1L, 1.5 + 0.7 * x1 + u + rnorm(T_len, 0, 0.5), NA_real_)
    # non-nested cluster: varies within panel
    bad_cl <- ((seq_len(T_len) + i) %% 5L) + 1L
    rows[[i]] <- data.frame(
      id = i, t = seq_len(T_len), cl = cl, bad_cl = bad_cl,
      x1 = x1, grp = grp, yb = yb, yo = yo, yc = yc, s_hk = sel, yhk = yhk
    )
  }
  df <- do.call(rbind, rows)

  res <- r3_run_kv(
    '
xtset id t
xtlogit yb x1, re intpoints(5) vce(cluster cl) nolog
display "KV:lg_nc=" e(N_clust)
display "KV:lg_cv=" e(clustvar)

xtologit yo x1, intpoints(5) vce(cluster cl) nolog
display "KV:ol_nc=" e(N_clust)
display "KV:ol_cv=" e(clustvar)

xtpoisson yc x1, re vce(cluster cl) nolog
display "KV:pg_nc=" e(N_clust)
display "KV:pg_cv=" e(clustvar)

xtpoisson yc x1, re normal intpoints(5) vce(cluster cl) nolog
display "KV:pn_nc=" e(N_clust)
display "KV:pn_cv=" e(clustvar)

xtmlogit yo x1, re intpoints(5) vce(cluster cl) nolog
display "KV:ml_nc=" e(N_clust)
display "KV:ml_cv=" e(clustvar)

xtheckman yhk x1, select(s_hk = x1 grp) intpoints(5) vce(cluster cl) nolog
display "KV:hk_nc=" e(N_clust)
display "KV:hk_cv=" e(clustvar)
',
    df = df
  )
  for (pfx in c("lg", "ol", "pg", "pn", "ml", "hk")) {
    expect_equal(as.integer(res$kv[[paste0(pfx, "_nc")]]), 10L)
    expect_equal(res$kv[[paste0(pfx, "_cv")]], "cl")
  }
  # Header prints clustering on cl (not id)
  expect_match(res$output, "clustering on cl|clusters in cl")

  # Non-nested cluster variable fails with r(498) on every RE nonlinear estimator
  cmds <- c(
    "xtlogit yb x1, re intpoints(5) vce(cluster bad_cl) nolog",
    "xtologit yo x1, intpoints(5) vce(cluster bad_cl) nolog",
    "xtpoisson yc x1, re vce(cluster bad_cl) nolog",
    "xtpoisson yc x1, re normal intpoints(5) vce(cluster bad_cl) nolog",
    "xtmlogit yo x1, re intpoints(5) vce(cluster bad_cl) nolog",
    "xtheckman yhk x1, select(s_hk = x1 grp) intpoints(5) vce(cluster bad_cl) nolog"
  )
  for (cm in cmds) {
    r3_expect_rc(paste0("xtset id t\n", cm), df = df, expected_rc = 498L)
  }
})

# ===========================================================================
# 9. P1.7: xtdata constant collision / index stability + stale timevar guards
# ===========================================================================
test_that("round3 P1.7: xtdata, drop, and xtdescribe keep panel/time metadata consistent", {
  df <- data.frame(
    constant = rep(77, 12),
    id = rep(1:3, each = 4),
    t = rep(1:4, times = 3),
    y = rnorm(12),
    x1 = rnorm(12)
  )
  res <- r3_run_kv(
    '
xtset id t
xtdata y x1, re ratio(0.5) clear
describe
summarize constant, meanonly
display "KV:cmean=" %21.15g r(mean)
display "KV:cmin=" %21.15g r(min)
',
    df = df
  )
  # theta_i = 1 - 1/sqrt(1 + 4*0.25) = 1 - 1/sqrt(2); constant = 1 - theta_i = 1/sqrt(2)
  expect_equal(as.numeric(res$kv$cmean), 1 / sqrt(2), tolerance = 1e-6)
  expect_equal(as.numeric(res$kv$cmin), 1 / sqrt(2), tolerance = 1e-6)

  # xtdata, be clears timevar so xtdescribe still succeeds
  r3_run_kv(
    '
xtset id t
xtdata y x1, be clear
xtdescribe
',
    df = df
  )
  # drop t clears timevar so xtdescribe still succeeds
  r3_run_kv(
    '
xtset id t
drop t
xtdescribe
',
    df = df
  )
})

# ===========================================================================
# 10. P2 checks: dates, list abbrev, quadchk, xtstreg _t0, xtivreg small, xtgee, irf
# ===========================================================================
test_that("round3 P2: date trim, list abbrev, quadchk args, xtstreg _t0, xtivreg small, xtgee, irf", {
  # Dates with whitespace around m/q separators
  res_dt <- r3_run_kv(
    '
display "KV:dm=" m(2020 m 3)
display "KV:dq=" q(2020 q 2)
'
  )
  expect_equal(as.integer(res_dt$kv$dm), (2020L - 1960L) * 12L + 2L)
  expect_equal(as.integer(res_dt$kv$dq), (2020L - 1960L) * 4L + 1L)

  set.seed(310)
  N <- 25L
  T_len <- 5L
  rows <- list()
  for (i in seq_len(N)) {
    u <- rnorm(1, 0, 0.6)
    myvar <- rnorm(T_len)
    z1 <- rnorm(T_len)
    e <- rnorm(T_len, 0, 0.5)
    w <- 0.6 * z1 + 0.3 * myvar + 0.4 * e + rnorm(T_len, 0, 0.3)
    y <- 1 + 0.7 * w + 0.5 * myvar + u + e
    yb <- as.integer(y > 1)
    rows[[i]] <- data.frame(
      id = i, t = seq_len(T_len), myvar = myvar, w = w, z1 = z1, y = y, yb = yb,
      t0 = 0, t_s = rexp(T_len, 0.5) + 0.1, d_s = 1L
    )
  }
  df <- do.call(rbind, rows)

  # list L.<abbrev>
  res_lst <- r3_run_kv("xtset id t\nlist id t L.myv in 1/5", df = df)
  expect_match(res_lst$output, "L\\.myv")

  # quadchk strict args
  r3_expect_rc("xtset id t\nxtlogit yb myvar, re intpoints(5) nolog\nquadchk foo", df = df, expected_rc = 198L)
  r3_expect_rc("xtset id t\nxtlogit yb myvar, re intpoints(5) nolog\nquadchk 8", df = df, expected_rc = 198L)

  # xtstreg delayed entry (_t0 > 0) -> r(498)
  df_del <- df
  df_del$t0[1L] <- 0.5
  df_del$t_s[1L] <- df_del$t_s[1L] + 0.5
  r3_expect_rc("xtset id t\nstset t_s, failure(d_s) enter(t0)\nxtstreg myvar, distribution(exponential) nolog", df = df_del, expected_rc = 498L)

  # xtivreg ..., fe small -> e(F), e(df_r)
  res_sm <- r3_run_kv(
    '
xtset id t
xtivreg y myvar (w = z1), fe small
display "KV:F=" %21.15g e(F)
display "KV:dfr=" e(df_r)
',
    df = df
  )
  expect_true(is.finite(as.numeric(res_sm$kv$F)))
  expect_gt(as.numeric(res_sm$kv$F), 0)
  expect_equal(as.integer(res_sm$kv$dfr), N * (T_len - 1L) - 2L)

  # xtgee corr(ar 1) gap check + rgf SE ratio
  df_g <- df[!(df$id == 1L & df$t == 3L), ]
  r3_expect_rc("xtset id t\nxtgee y myvar, family(gaussian) corr(ar 1) nolog", df = df_g, expected_rc = 459L)
  res_gee <- r3_run_kv(
    '
xtset id t
xtgee y myvar, family(gaussian) corr(ar 1) force nolog
display "KV:force_ok=1"
xtgee y myvar, family(gaussian) corr(independent) vce(robust) nolog
display "KV:se0=" %21.15g _se[myvar]
xtgee y myvar, family(gaussian) corr(independent) vce(robust) rgf nolog
display "KV:se1=" %21.15g _se[myvar]
display "KV:N=" e(N)
',
    df = df
  )
  expect_equal(res_gee$kv$force_ok, "1")
  n_g <- as.numeric(res_gee$kv$N)
  expect_equal(
    as.numeric(res_gee$kv$se1) / as.numeric(res_gee$kv$se0),
    sqrt((n_g - 1) / (n_g - 2)),
    tolerance = 1e-6
  )

  # xtvar -> irf create -> unrelated regress -> irf table/graph oirf, irf(m1)
  res_irf <- r3_run_kv(
    '
xtset id t
xtvar y myvar, lags(1)
irf create m1, step(4)
regress y myvar
irf table oirf, irf(m1)
irf graph oirf, irf(m1)
graph export "xtvar-oirf.svg", replace
',
    df = df
  )
  expect_match(res_irf$output, "oirf")
  expect_true(file.exists(file.path(res_irf$workdir, "xtvar-oirf.svg")))
})
